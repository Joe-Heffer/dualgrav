#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#ifndef _WIN32
#include <pthread.h>
#endif
#endif

static const double PI = 3.14159265358979323846;
/* Exact match to dualgrav.units.G = 4.30091e-3 * 1.0227**2. */
static const double G_CONST = 0.0044983875299139;
static const double INV_SQRT2 = 0.70710678118654752440;

static double TANH_TBL[641];

/* Set in worker processes, which must run on one thread. After a fork, the
 * OpenMP runtime of GCC deadlocks if the parent has already started its threads.
 * Workers of any start method would also share the processors between them. */
static int in_worker = 0;

/* Processors that the process may use, from dualgrav.compute. */
static int cpu_limit = 1;

static int thread_count(void) {
#ifdef _OPENMP
    if (in_worker) {
        return 1;
    }
    int threads = omp_get_max_threads();
    /* A number that the user set is kept. */
    if (getenv("OMP_NUM_THREADS") == NULL && threads > cpu_limit) {
        threads = cpu_limit;
    }
    return threads;
#else
    return 1;
#endif
}

#if defined(_OPENMP) && !defined(_WIN32)
static void mark_worker(void) {
    in_worker = 1;
}
#endif

static int init_cpu_limit(void) {
    PyObject *module = PyImport_ImportModule("dualgrav.compute");
    if (module == NULL) {
        return -1;
    }
    PyObject *count = PyObject_CallMethod(module, "available_cpus", NULL);
    Py_DECREF(module);
    if (count == NULL) {
        return -1;
    }
    cpu_limit = (int)PyLong_AsLong(count);
    Py_DECREF(count);
    return PyErr_Occurred() ? -1 : 0;
}

/* Mark a forked child, and a process that multiprocessing started afresh. */
static int init_workers(void) {
#if defined(_OPENMP) && !defined(_WIN32)
    if (pthread_atfork(NULL, NULL, mark_worker) != 0) {
        PyErr_SetString(PyExc_OSError, "pthread_atfork failed");
        return -1;
    }
#endif
    PyObject *module = PyImport_ImportModule("multiprocessing");
    if (module == NULL) {
        return -1;
    }
    PyObject *parent = PyObject_CallMethod(module, "parent_process", NULL);
    Py_DECREF(module);
    if (parent == NULL) {
        return -1;
    }
    if (parent != Py_None) {
        in_worker = 1;
    }
    Py_DECREF(parent);
    return 0;
}

static void init_tanh_table(void) {
    for (int k = 0; k <= 640; ++k) {
        TANH_TBL[k] = tanh((double)k * (1.0 / 32.0));
    }
}

/* Full double-precision tanh(x) (max error < 4e-16) using the addition identity
 * tanh(x_k + d) = (tanh(x_k) + tanh(d)) / (1 + tanh(x_k) * tanh(d)) on a 5 KB
 * L1-resident table with |d| <= 1/64. */
static inline double fast_tanh(double x) {
    double ax = x < 0.0 ? -x : x;
    if (!(ax < 19.5)) {
        return isnan(x) ? x : (x < 0.0 ? -1.0 : 1.0);
    }
    int k = (int)(ax * 32.0 + 0.5);
    double d = ax - (double)k * (1.0 / 32.0);
    double d2 = d * d;
    double td =
        d * (1.0 + d2 * (-1.0 / 3.0 + d2 * (2.0 / 15.0 + d2 * (-17.0 / 315.0))));
    double tk = TANH_TBL[k];
    double t = (tk + td) / (1.0 + tk * td);
    return x < 0.0 ? -t : t;
}

static inline double spiral_factor(
    double t, double f_amp, double f_freq, double f_phase, double f_ramp
) {
    double growth = 1.0;
    if (f_ramp > 0.0 && t < f_ramp) {
        double s = sin(0.5 * PI * t / f_ramp);
        growth = s * s;
    }
    return -f_amp * growth * sin(f_freq * t + f_phase);
}

static inline void locate_point(
    double z,
    double z_max,
    double inv_spacing,
    double max_pos,
    Py_ssize_t max_idx,
    Py_ssize_t *out_idx,
    double *out_frac
) {
    double pos = (z + z_max) * inv_spacing;
    if (pos < 0.0) {
        pos = 0.0;
    } else if (pos > max_pos) {
        pos = max_pos;
    }
    Py_ssize_t idx = (Py_ssize_t)pos;
    if (idx > max_idx) {
        idx = max_idx;
    }
    *out_idx = idx;
    *out_frac = pos - (double)idx;
}

static int get_double_buffer(
    PyObject *obj, int writable, Py_buffer *view, const char *name
) {
    int flags = PyBUF_ND | PyBUF_C_CONTIGUOUS | PyBUF_FORMAT;
    if (writable) {
        flags |= PyBUF_WRITABLE;
    }
    if (PyObject_GetBuffer(obj, view, flags) != 0) {
        return -1;
    }
    if (view->itemsize != (Py_ssize_t)sizeof(double) ||
        view->format == NULL || strcmp(view->format, "d") != 0) {
        PyBuffer_Release(view);
        PyErr_Format(PyExc_TypeError, "%s must be a contiguous float64 buffer", name);
        return -1;
    }
    return 0;
}

static int get_u8_buffer(PyObject *obj, Py_buffer *view, const char *name) {
    int flags = PyBUF_ND | PyBUF_C_CONTIGUOUS | PyBUF_FORMAT;
    if (PyObject_GetBuffer(obj, view, flags) != 0) {
        return -1;
    }
    if (view->itemsize != 1 || view->format == NULL ||
        (strcmp(view->format, "B") != 0 && strcmp(view->format, "?") != 0)) {
        PyBuffer_Release(view);
        PyErr_Format(PyExc_TypeError, "%s must be a contiguous uint8/bool buffer", name);
        return -1;
    }
    return 0;
}

static PyObject *evolve_particles_c(PyObject *Py_UNUSED(self), PyObject *args) {
    PyObject *z_obj, *v_obj, *w_obj, *hist_obj;
    double halo_density, dt, z_max, edge_limit;
    double f_amp, f_freq, f_inv_h, f_phase, f_ramp;
    Py_ssize_t n_steps;
    int forcing_kind;

    if (!PyArg_ParseTuple(
            args,
            "OOOOddnddiddddd",
            &z_obj,
            &v_obj,
            &w_obj,
            &hist_obj,
            &halo_density,
            &dt,
            &n_steps,
            &z_max,
            &edge_limit,
            &forcing_kind,
            &f_amp,
            &f_freq,
            &f_inv_h,
            &f_phase,
            &f_ramp
        )) {
        return NULL;
    }

    Py_buffer z_buf, v_buf, w_buf, hist_buf;
    if (get_double_buffer(z_obj, 1, &z_buf, "z") != 0) {
        return NULL;
    }
    if (get_double_buffer(v_obj, 1, &v_buf, "v") != 0) {
        PyBuffer_Release(&z_buf);
        return NULL;
    }
    if (get_double_buffer(w_obj, 0, &w_buf, "weight") != 0) {
        PyBuffer_Release(&z_buf);
        PyBuffer_Release(&v_buf);
        return NULL;
    }
    if (get_double_buffer(hist_obj, 1, &hist_buf, "history") != 0) {
        PyBuffer_Release(&z_buf);
        PyBuffer_Release(&v_buf);
        PyBuffer_Release(&w_buf);
        return NULL;
    }

    Py_ssize_t n = z_buf.len / (Py_ssize_t)sizeof(double);
    Py_ssize_t n_v = v_buf.len / (Py_ssize_t)sizeof(double);
    Py_ssize_t n_w = w_buf.len / (Py_ssize_t)sizeof(double);
    if (n != n_v || n != n_w || hist_buf.ndim != 2 ||
        hist_buf.shape[0] != n_steps + 1 || hist_buf.shape[1] < 3) {
        PyBuffer_Release(&z_buf);
        PyBuffer_Release(&v_buf);
        PyBuffer_Release(&w_buf);
        PyBuffer_Release(&hist_buf);
        PyErr_SetString(PyExc_ValueError, "invalid array shapes in evolve_particles_c");
        return NULL;
    }

    double *z = (double *)z_buf.buf;
    double *v = (double *)v_buf.buf;
    const double *weight = (const double *)w_buf.buf;
    double *history = (double *)hist_buf.buf;
    Py_ssize_t n_z = hist_buf.shape[1];

    double *mass = (double *)calloc((size_t)n_z, sizeof(double));
    double *next_mass = (double *)calloc((size_t)n_z, sizeof(double));
    double *dg = (double *)malloc((size_t)(n_z - 1) * sizeof(double));

    int max_threads = thread_count();
    double *thread_mass = (double *)malloc((size_t)max_threads * (size_t)n_z * sizeof(double));
    if (mass == NULL || next_mass == NULL || dg == NULL || thread_mass == NULL) {
        free(mass);
        free(next_mass);
        free(dg);
        free(thread_mass);
        PyBuffer_Release(&z_buf);
        PyBuffer_Release(&v_buf);
        PyBuffer_Release(&w_buf);
        PyBuffer_Release(&hist_buf);
        return PyErr_NoMemory();
    }

    Py_ssize_t bad_step = 0;

    Py_BEGIN_ALLOW_THREADS
    double inv_spacing = (double)(n_z - 1) / (2.0 * z_max);
    double max_pos = (double)(n_z - 1);
    Py_ssize_t max_idx = n_z - 2;
    double two_pi_g = 2.0 * PI * G_CONST;
    double halo_coeff = -4.0 * PI * G_CONST * halo_density;

    double total = 0.0;
    for (Py_ssize_t i = 0; i < n; ++i) {
        total += weight[i];
    }

    /* Initial deposit at step 0. */
    memset(thread_mass, 0, (size_t)max_threads * (size_t)n_z * sizeof(double));
    #ifdef _OPENMP
    #pragma omp parallel num_threads(max_threads) if(n >= 4096)
    #endif
    {
        int tid = 0;
        #ifdef _OPENMP
        tid = omp_get_thread_num();
        #endif
        double *local = thread_mass + (Py_ssize_t)tid * n_z;
        #ifdef _OPENMP
        #pragma omp for schedule(static)
        #endif
        for (Py_ssize_t i = 0; i < n; ++i) {
            Py_ssize_t idx;
            double frac;
            locate_point(z[i], z_max, inv_spacing, max_pos, max_idx, &idx, &frac);
            double wi = weight[i];
            double upper = wi * frac;
            local[idx] += wi - upper;
            local[idx + 1] += upper;
        }
    }
    for (int t = 0; t < max_threads; ++t) {
        const double *local = thread_mass + (Py_ssize_t)t * n_z;
        for (Py_ssize_t j = 0; j < n_z; ++j) {
            mass[j] += local[j];
        }
    }

    for (Py_ssize_t step = 0; step <= n_steps; ++step) {
        double lost = (mass[0] + mass[n_z - 1]) / total;
        if (lost > edge_limit) {
            bad_step = step + 1;
            break;
        }

        double mass_sum = 0.0;
        for (Py_ssize_t j = 0; j < n_z; ++j) {
            mass_sum += mass[j];
        }
        double *gravity = history + step * n_z;
        double cum = 0.0;
        for (Py_ssize_t j = 0; j < n_z; ++j) {
            double m = mass[j];
            double below = cum + 0.5 * m;
            cum += m;
            gravity[j] = two_pi_g * (mass_sum - 2.0 * below);
        }
        for (Py_ssize_t j = 0; j < n_z - 1; ++j) {
            dg[j] = gravity[j + 1] - gravity[j];
        }

        double kick_dt = (step == 0) ? (0.5 * dt) : dt;
        int do_drift = (step < n_steps);
        double f_coeff = 0.0;
        if (forcing_kind == 1) {
            f_coeff = spiral_factor((double)step * dt, f_amp, f_freq, f_phase, f_ramp);
        }

        if (do_drift) {
            memset(thread_mass, 0, (size_t)max_threads * (size_t)n_z * sizeof(double));
        }

        #ifdef _OPENMP
        #pragma omp parallel num_threads(max_threads) if(n >= 4096)
        #endif
        {
            int tid = 0;
            #ifdef _OPENMP
            tid = omp_get_thread_num();
            #endif
            double *local = thread_mass + (Py_ssize_t)tid * n_z;
            #ifdef _OPENMP
            #pragma omp for schedule(static)
            #endif
            for (Py_ssize_t i = 0; i < n; ++i) {
                double zi = z[i];
                Py_ssize_t idx;
                double frac;
                locate_point(zi, z_max, inv_spacing, max_pos, max_idx, &idx, &frac);
                double acc = gravity[idx] + frac * dg[idx] + halo_coeff * zi;
                if (forcing_kind == 1) {
                    acc += f_coeff * fast_tanh(zi * f_inv_h);
                }
                double vi = v[i] + acc * kick_dt;
                v[i] = vi;
                if (do_drift) {
                    zi += vi * dt;
                    z[i] = zi;
                    locate_point(zi, z_max, inv_spacing, max_pos, max_idx, &idx, &frac);
                    double wi = weight[i];
                    double upper = wi * frac;
                    local[idx] += wi - upper;
                    local[idx + 1] += upper;
                }
            }
        }

        if (do_drift) {
            memset(next_mass, 0, (size_t)n_z * sizeof(double));
            for (int t = 0; t < max_threads; ++t) {
                const double *local = thread_mass + (Py_ssize_t)t * n_z;
                for (Py_ssize_t j = 0; j < n_z; ++j) {
                    next_mass[j] += local[j];
                }
            }
            double *tmp = mass;
            mass = next_mass;
            next_mass = tmp;
        }
    }
    Py_END_ALLOW_THREADS

    free(mass);
    free(next_mass);
    free(dg);
    free(thread_mass);
    PyBuffer_Release(&z_buf);
    PyBuffer_Release(&v_buf);
    PyBuffer_Release(&w_buf);
    PyBuffer_Release(&hist_buf);
    return PyLong_FromSsize_t(bad_step);
}

static PyObject *trace_back_history_c(PyObject *Py_UNUSED(self), PyObject *args) {
    PyObject *z_obj, *v_obj, *hist_obj;
    double halo_density, dt, z_max;
    double f_amp, f_freq, f_inv_h, f_phase, f_ramp;
    Py_ssize_t every, n_outputs;
    int forcing_kind;

    if (!PyArg_ParseTuple(
            args,
            "OOOddnndiddddd",
            &z_obj,
            &v_obj,
            &hist_obj,
            &halo_density,
            &dt,
            &every,
            &n_outputs,
            &z_max,
            &forcing_kind,
            &f_amp,
            &f_freq,
            &f_inv_h,
            &f_phase,
            &f_ramp
        )) {
        return NULL;
    }

    Py_buffer z_buf, v_buf, hist_buf;
    if (get_double_buffer(z_obj, 1, &z_buf, "z_all") != 0) {
        return NULL;
    }
    if (get_double_buffer(v_obj, 1, &v_buf, "v_all") != 0) {
        PyBuffer_Release(&z_buf);
        return NULL;
    }
    if (get_double_buffer(hist_obj, 0, &hist_buf, "disc_history") != 0) {
        PyBuffer_Release(&z_buf);
        PyBuffer_Release(&v_buf);
        return NULL;
    }

    Py_ssize_t total_pts = z_buf.len / (Py_ssize_t)sizeof(double);
    Py_ssize_t total_v = v_buf.len / (Py_ssize_t)sizeof(double);
    if (total_pts != total_v || total_pts % (n_outputs + 1) != 0 ||
        hist_buf.ndim != 2 || hist_buf.shape[0] <= n_outputs * every ||
        hist_buf.shape[1] < 3) {
        PyBuffer_Release(&z_buf);
        PyBuffer_Release(&v_buf);
        PyBuffer_Release(&hist_buf);
        PyErr_SetString(PyExc_ValueError, "invalid array shapes in trace_back_history_c");
        return NULL;
    }

    double *z_all = (double *)z_buf.buf;
    double *v_all = (double *)v_buf.buf;
    const double *disc = (const double *)hist_buf.buf;
    Py_ssize_t m = total_pts / (n_outputs + 1);
    Py_ssize_t n_z = hist_buf.shape[1];
    int oom = 0;

    Py_BEGIN_ALLOW_THREADS
    double inv_spacing = (double)(n_z - 1) / (2.0 * z_max);
    double max_pos = (double)(n_z - 1);
    Py_ssize_t max_idx = n_z - 2;
    double halo_coeff = -4.0 * PI * G_CONST * halo_density;
    double half_dt = 0.5 * dt;

    #ifdef _OPENMP
    #pragma omp parallel num_threads(thread_count())
    #endif
    {
        double *pull = (double *)malloc((size_t)m * sizeof(double));
        if (pull == NULL) {
            #ifdef _OPENMP
            #pragma omp atomic write
            #endif
            oom = 1;
        } else {
            #ifdef _OPENMP
            #pragma omp for schedule(dynamic)
            #endif
            for (Py_ssize_t output = 1; output <= n_outputs; ++output) {
                double *z = z_all + output * m;
                double *v = v_all + output * m;
                Py_ssize_t n_steps_out = output * every;
                const double *g = disc + n_steps_out * n_z;
                double f_coeff = 0.0;
                if (forcing_kind == 1) {
                    f_coeff = spiral_factor(
                        (double)n_steps_out * dt, f_amp, f_freq, f_phase, f_ramp
                    );
                    for (Py_ssize_t j = 0; j < m; ++j) {
                        double zj = z[j];
                        Py_ssize_t idx;
                        double frac;
                        locate_point(
                            zj, z_max, inv_spacing, max_pos, max_idx, &idx, &frac
                        );
                        double lower = g[idx];
                        pull[j] = lower + frac * (g[idx + 1] - lower) +
                                  halo_coeff * zj + f_coeff * fast_tanh(zj * f_inv_h);
                    }
                    for (Py_ssize_t step = n_steps_out; step > 0; --step) {
                        Py_ssize_t prev_step = step - 1;
                        g = disc + prev_step * n_z;
                        f_coeff = spiral_factor(
                            (double)prev_step * dt, f_amp, f_freq, f_phase, f_ramp
                        );
                        for (Py_ssize_t j = 0; j < m; ++j) {
                            double vj = v[j] - pull[j] * half_dt;
                            double zj = z[j] - vj * dt;
                            z[j] = zj;
                            Py_ssize_t idx;
                            double frac;
                            locate_point(
                                zj, z_max, inv_spacing, max_pos, max_idx, &idx, &frac
                            );
                            double lower = g[idx];
                            double acc = lower + frac * (g[idx + 1] - lower) +
                                         halo_coeff * zj +
                                         f_coeff * fast_tanh(zj * f_inv_h);
                            pull[j] = acc;
                            v[j] = vj - acc * half_dt;
                        }
                    }
                } else {
                    for (Py_ssize_t j = 0; j < m; ++j) {
                        double zj = z[j];
                        Py_ssize_t idx;
                        double frac;
                        locate_point(
                            zj, z_max, inv_spacing, max_pos, max_idx, &idx, &frac
                        );
                        double lower = g[idx];
                        pull[j] =
                            lower + frac * (g[idx + 1] - lower) + halo_coeff * zj;
                    }
                    for (Py_ssize_t step = n_steps_out; step > 0; --step) {
                        g = disc + (step - 1) * n_z;
                        for (Py_ssize_t j = 0; j < m; ++j) {
                            double vj = v[j] - pull[j] * half_dt;
                            double zj = z[j] - vj * dt;
                            z[j] = zj;
                            Py_ssize_t idx;
                            double frac;
                            locate_point(
                                zj, z_max, inv_spacing, max_pos, max_idx, &idx, &frac
                            );
                            double lower = g[idx];
                            double acc =
                                lower + frac * (g[idx + 1] - lower) + halo_coeff * zj;
                            pull[j] = acc;
                            v[j] = vj - acc * half_dt;
                        }
                    }
                }
            }
            free(pull);
        }
    }
    Py_END_ALLOW_THREADS

    PyBuffer_Release(&z_buf);
    PyBuffer_Release(&v_buf);
    PyBuffer_Release(&hist_buf);
    if (oom) {
        return PyErr_NoMemory();
    }
    Py_RETURN_NONE;
}

static PyObject *leapfrog_dischalo_c(PyObject *Py_UNUSED(self), PyObject *args) {
    PyObject *z_obj, *v_obj;
    double surface_density, scale_height, halo_density, dt;
    Py_ssize_t n_steps;

    if (!PyArg_ParseTuple(
            args,
            "OOddddn",
            &z_obj,
            &v_obj,
            &surface_density,
            &scale_height,
            &halo_density,
            &dt,
            &n_steps
        )) {
        return NULL;
    }

    Py_buffer z_buf, v_buf;
    if (get_double_buffer(z_obj, 1, &z_buf, "z") != 0) {
        return NULL;
    }
    if (get_double_buffer(v_obj, 1, &v_buf, "v") != 0) {
        PyBuffer_Release(&z_buf);
        return NULL;
    }

    Py_ssize_t n = z_buf.len / (Py_ssize_t)sizeof(double);
    Py_ssize_t n_v = v_buf.len / (Py_ssize_t)sizeof(double);
    if (n != n_v) {
        PyBuffer_Release(&z_buf);
        PyBuffer_Release(&v_buf);
        PyErr_SetString(PyExc_ValueError, "z and v must have the same size");
        return NULL;
    }

    double *z = (double *)z_buf.buf;
    double *v = (double *)v_buf.buf;

    Py_BEGIN_ALLOW_THREADS
    double disc_coeff = -2.0 * PI * G_CONST * surface_density;
    double inv_h = 1.0 / scale_height;
    double halo_coeff = -4.0 * PI * G_CONST * halo_density;
    double half_dt = 0.5 * dt;

    #ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(thread_count()) if(n >= 4096)
    #endif
    for (Py_ssize_t i = 0; i < n; ++i) {
        double zi = z[i];
        double vi = v[i];
        double pull = disc_coeff * fast_tanh(zi * inv_h) + halo_coeff * zi;
        for (Py_ssize_t step = 0; step < n_steps; ++step) {
            vi += pull * half_dt;
            zi += vi * dt;
            pull = disc_coeff * fast_tanh(zi * inv_h) + halo_coeff * zi;
            vi += pull * half_dt;
        }
        z[i] = zi;
        v[i] = vi;
    }
    Py_END_ALLOW_THREADS

    PyBuffer_Release(&z_buf);
    PyBuffer_Release(&v_buf);
    Py_RETURN_NONE;
}

static PyObject *trace_back_dischalo_forced_c(
    PyObject *Py_UNUSED(self), PyObject *args
) {
    PyObject *z_obj, *v_obj;
    double surface_density, scale_height, halo_density, dt;
    double f_amp, f_freq, f_inv_h, f_phase, f_ramp;
    Py_ssize_t every, n_outputs;

    if (!PyArg_ParseTuple(
            args,
            "OOddddnnddddd",
            &z_obj,
            &v_obj,
            &surface_density,
            &scale_height,
            &halo_density,
            &dt,
            &every,
            &n_outputs,
            &f_amp,
            &f_freq,
            &f_inv_h,
            &f_phase,
            &f_ramp
        )) {
        return NULL;
    }

    Py_buffer z_buf, v_buf;
    if (get_double_buffer(z_obj, 1, &z_buf, "z_all") != 0) {
        return NULL;
    }
    if (get_double_buffer(v_obj, 1, &v_buf, "v_all") != 0) {
        PyBuffer_Release(&z_buf);
        return NULL;
    }

    Py_ssize_t total_pts = z_buf.len / (Py_ssize_t)sizeof(double);
    Py_ssize_t total_v = v_buf.len / (Py_ssize_t)sizeof(double);
    if (total_pts != total_v || total_pts % (n_outputs + 1) != 0) {
        PyBuffer_Release(&z_buf);
        PyBuffer_Release(&v_buf);
        PyErr_SetString(
            PyExc_ValueError, "invalid array shapes in trace_back_dischalo_forced_c"
        );
        return NULL;
    }

    double *z_all = (double *)z_buf.buf;
    double *v_all = (double *)v_buf.buf;
    Py_ssize_t m = total_pts / (n_outputs + 1);
    int oom = 0;

    Py_BEGIN_ALLOW_THREADS
    double disc_coeff = -2.0 * PI * G_CONST * surface_density;
    double inv_h = 1.0 / scale_height;
    double halo_coeff = -4.0 * PI * G_CONST * halo_density;
    double half_dt = 0.5 * dt;
    int same_h = (f_inv_h == inv_h);

    #ifdef _OPENMP
    #pragma omp parallel num_threads(thread_count())
    #endif
    {
        double *pull = (double *)malloc((size_t)m * sizeof(double));
        if (pull == NULL) {
            #ifdef _OPENMP
            #pragma omp atomic write
            #endif
            oom = 1;
        } else {
            #ifdef _OPENMP
            #pragma omp for schedule(dynamic)
            #endif
            for (Py_ssize_t output = 1; output <= n_outputs; ++output) {
                double *z = z_all + output * m;
                double *v = v_all + output * m;
                Py_ssize_t n_steps_out = output * every;
                double f_coeff = spiral_factor(
                    (double)n_steps_out * dt, f_amp, f_freq, f_phase, f_ramp
                );
                if (same_h) {
                    double combined = disc_coeff + f_coeff;
                    for (Py_ssize_t j = 0; j < m; ++j) {
                        double zj = z[j];
                        pull[j] = combined * fast_tanh(zj * inv_h) + halo_coeff * zj;
                    }
                    for (Py_ssize_t step = n_steps_out; step > 0; --step) {
                        f_coeff = spiral_factor(
                            (double)(step - 1) * dt, f_amp, f_freq, f_phase, f_ramp
                        );
                        combined = disc_coeff + f_coeff;
                        for (Py_ssize_t j = 0; j < m; ++j) {
                            double vj = v[j] - pull[j] * half_dt;
                            double zj = z[j] - vj * dt;
                            z[j] = zj;
                            double acc =
                                combined * fast_tanh(zj * inv_h) + halo_coeff * zj;
                            pull[j] = acc;
                            v[j] = vj - acc * half_dt;
                        }
                    }
                } else {
                    for (Py_ssize_t j = 0; j < m; ++j) {
                        double zj = z[j];
                        pull[j] = disc_coeff * fast_tanh(zj * inv_h) + halo_coeff * zj +
                                  f_coeff * fast_tanh(zj * f_inv_h);
                    }
                    for (Py_ssize_t step = n_steps_out; step > 0; --step) {
                        f_coeff = spiral_factor(
                            (double)(step - 1) * dt, f_amp, f_freq, f_phase, f_ramp
                        );
                        for (Py_ssize_t j = 0; j < m; ++j) {
                            double vj = v[j] - pull[j] * half_dt;
                            double zj = z[j] - vj * dt;
                            z[j] = zj;
                            double acc = disc_coeff * fast_tanh(zj * inv_h) +
                                         halo_coeff * zj +
                                         f_coeff * fast_tanh(zj * f_inv_h);
                            pull[j] = acc;
                            v[j] = vj - acc * half_dt;
                        }
                    }
                }
            }
            free(pull);
        }
    }
    Py_END_ALLOW_THREADS

    PyBuffer_Release(&z_buf);
    PyBuffer_Release(&v_buf);
    if (oom) {
        return PyErr_NoMemory();
    }
    Py_RETURN_NONE;
}

static PyObject *noisy_score_c(PyObject *Py_UNUSED(self), PyObject *args) {
    PyObject *size_obj, *error_obj, *pos_obj, *th_obj, *tpr_obj, *fpr_obj;

    if (!PyArg_ParseTuple(
            args, "OOOOOO", &size_obj, &error_obj, &pos_obj, &th_obj, &tpr_obj, &fpr_obj
        )) {
        return NULL;
    }

    Py_buffer size_buf, err_buf, pos_buf, th_buf, tpr_buf, fpr_buf;
    if (get_double_buffer(size_obj, 0, &size_buf, "size") != 0) {
        return NULL;
    }
    if (get_double_buffer(error_obj, 0, &err_buf, "error") != 0) {
        PyBuffer_Release(&size_buf);
        return NULL;
    }
    if (get_u8_buffer(pos_obj, &pos_buf, "pos") != 0) {
        PyBuffer_Release(&size_buf);
        PyBuffer_Release(&err_buf);
        return NULL;
    }
    if (get_double_buffer(th_obj, 0, &th_buf, "thresholds") != 0) {
        PyBuffer_Release(&size_buf);
        PyBuffer_Release(&err_buf);
        PyBuffer_Release(&pos_buf);
        return NULL;
    }
    if (get_double_buffer(tpr_obj, 1, &tpr_buf, "tpr") != 0) {
        PyBuffer_Release(&size_buf);
        PyBuffer_Release(&err_buf);
        PyBuffer_Release(&pos_buf);
        PyBuffer_Release(&th_buf);
        return NULL;
    }
    if (get_double_buffer(fpr_obj, 1, &fpr_buf, "fpr") != 0) {
        PyBuffer_Release(&size_buf);
        PyBuffer_Release(&err_buf);
        PyBuffer_Release(&pos_buf);
        PyBuffer_Release(&th_buf);
        PyBuffer_Release(&tpr_buf);
        return NULL;
    }

    Py_ssize_t n = size_buf.len / (Py_ssize_t)sizeof(double);
    Py_ssize_t n_e = err_buf.len / (Py_ssize_t)sizeof(double);
    Py_ssize_t n_th = th_buf.len / (Py_ssize_t)sizeof(double);
    Py_ssize_t n_tpr = tpr_buf.len / (Py_ssize_t)sizeof(double);
    Py_ssize_t n_fpr = fpr_buf.len / (Py_ssize_t)sizeof(double);
    if (n != n_e || n != pos_buf.len || n_th != n_tpr || n_th != n_fpr) {
        PyBuffer_Release(&size_buf);
        PyBuffer_Release(&err_buf);
        PyBuffer_Release(&pos_buf);
        PyBuffer_Release(&th_buf);
        PyBuffer_Release(&tpr_buf);
        PyBuffer_Release(&fpr_buf);
        PyErr_SetString(PyExc_ValueError, "invalid array shapes in noisy_score_c");
        return NULL;
    }

    const double *size = (const double *)size_buf.buf;
    const double *error = (const double *)err_buf.buf;
    const unsigned char *pos = (const unsigned char *)pos_buf.buf;
    const double *thresholds = (const double *)th_buf.buf;
    double *tpr = (double *)tpr_buf.buf;
    double *fpr = (double *)fpr_buf.buf;

    double *inv_error = (double *)malloc((size_t)n * sizeof(double));
    if (inv_error == NULL) {
        PyBuffer_Release(&size_buf);
        PyBuffer_Release(&err_buf);
        PyBuffer_Release(&pos_buf);
        PyBuffer_Release(&th_buf);
        PyBuffer_Release(&tpr_buf);
        PyBuffer_Release(&fpr_buf);
        return PyErr_NoMemory();
    }

    Py_BEGIN_ALLOW_THREADS
    double n_pos = 0.0, n_neg = 0.0;
    for (Py_ssize_t j = 0; j < n; ++j) {
        inv_error[j] = 1.0 / error[j];
        if (pos[j]) {
            n_pos += 1.0;
        } else {
            n_neg += 1.0;
        }
    }
    double inv_pos = 1.0 / n_pos;
    double inv_neg = 1.0 / n_neg;

    #ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(thread_count()) if(n_th * n >= 100000)
    #endif
    for (Py_ssize_t i = 0; i < n_th; ++i) {
        double th = thresholds[i];
        double tp = 0.0;
        double fp = 0.0;
        for (Py_ssize_t j = 0; j < n; ++j) {
            double inv_e = inv_error[j];
            double s = size[j];
            double a = (th - s) * inv_e;
            double f = (a > 9.0) ? 0.0 : 0.5 * erfc(a * INV_SQRT2);
            double b = (th + s) * inv_e;
            if (b <= 9.0) {
                f += 0.5 * erfc(b * INV_SQRT2);
            }
            if (pos[j]) {
                tp += f;
            } else {
                fp += f;
            }
        }
        tpr[i] = tp * inv_pos;
        fpr[i] = fp * inv_neg;
    }
    Py_END_ALLOW_THREADS

    free(inv_error);
    PyBuffer_Release(&size_buf);
    PyBuffer_Release(&err_buf);
    PyBuffer_Release(&pos_buf);
    PyBuffer_Release(&th_buf);
    PyBuffer_Release(&tpr_buf);
    PyBuffer_Release(&fpr_buf);
    Py_RETURN_NONE;
}

static PyMethodDef module_methods[] = {
    {"evolve_particles_c", evolve_particles_c, METH_VARARGS,
     "Evolve self-gravitating particles in place."},
    {"trace_back_history_c", trace_back_history_c, METH_VARARGS,
     "Trace orbits backwards through a stored gravity history."},
    {"leapfrog_dischalo_c", leapfrog_dischalo_c, METH_VARARGS,
     "Advance orbits in a DiscHaloPotential with leapfrog."},
    {"trace_back_dischalo_forced_c", trace_back_dischalo_forced_c, METH_VARARGS,
     "Trace orbits backwards in a forced DiscHaloPotential."},
    {"noisy_score_c", noisy_score_c, METH_VARARGS,
     "Compute exact Gaussian-smoothed ROC TPR and FPR curves."},
    {NULL, NULL, 0, NULL},
};

static struct PyModuleDef kernels_module = {
    PyModuleDef_HEAD_INIT,
    "_kernels",
    "C99 acceleration kernels for dualgrav.",
    -1,
    module_methods,
};

PyMODINIT_FUNC PyInit__kernels(void) {
    init_tanh_table();
    if (init_cpu_limit() != 0 || init_workers() != 0) {
        return NULL;
    }
    return PyModule_Create(&kernels_module);
}
