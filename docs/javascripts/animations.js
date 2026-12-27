// Animations of the toy model. The numbers come from scripts/animation_data.py.
//
// Each player is a <div data-player="spiral|kicks"> that holds a still figure.
// The still figure stays if the data cannot be loaded. Its address also gives
// the folder that holds the data.
(() => {
  const POPULATIONS = { cold: "#257de0", hot: "#f47230" };
  const KICKS = { uniform: "Uniform kick", breathing: "Breathing kick", mixed: "Mixed kick" };
  const NS = "http://www.w3.org/2000/svg";
  const FRAMES_PER_SECOND = 12;

  const el = (tag, attributes = {}, parent) => {
    const node = document.createElement(tag);
    Object.assign(node, attributes);
    parent?.append(node);
    return node;
  };
  const svg = (tag, attributes, parent) => {
    const node = document.createElementNS(NS, tag);
    for (const [key, value] of Object.entries(attributes)) node.setAttribute(key, value);
    parent?.append(node);
    return node;
  };
  const text = (parent, x, y, content, anchor = "middle") => {
    const node = svg("text", { x, y, "text-anchor": anchor, class: "dg-label" }, parent);
    node.textContent = content;
    return node;
  };
  const signed = (value) => (value >= 0 ? "+" : "−") + Math.abs(value).toFixed(3);

  // A line chart with fixed axes. Returns a function that maps data to the page.
  function axes(parent, { height, x, y, xTicks, yTicks, xTitle, yTitle, label }) {
    // Draw at about the size on screen, so that text stays readable on a phone.
    const width = Math.min(Math.max(parent.clientWidth, 300), 640);
    const chart = svg("svg", { viewBox: `0 0 ${width} ${height}`, role: "img", "aria-label": label }, parent);
    const left = 52, right = width - 14, top = 24, bottom = height - 38;
    const px = (value) => left + ((value - x[0]) / (x[1] - x[0])) * (right - left);
    const py = (value) => bottom - ((value - y[0]) / (y[1] - y[0])) * (bottom - top);
    for (const tick of yTicks) {
      svg("line", { x1: left, x2: right, y1: py(tick), y2: py(tick), class: tick === 0 ? "dg-zero" : "dg-grid" }, chart);
      text(chart, left - 6, py(tick) + 4, String(tick).replace("-", "−"), "end");
    }
    for (const tick of xTicks) text(chart, px(tick), bottom + 15, String(tick).replace("-", "−"));
    text(chart, (left + right) / 2, height - 4, xTitle);
    text(chart, 0, 12, yTitle, "start");
    const points = (xs, ys) => xs.map((value, i) => `${px(value).toFixed(1)},${py(ys[i]).toFixed(1)}`).join(" ");
    const line = (xs, ys, attributes) =>
      svg("polyline", { points: points(xs, ys), fill: "none", "stroke-width": 2, ...attributes }, chart);
    return { chart, px, py, points, line, left, right, top, bottom };
  }

  // Buttons to choose a kick, play or pause, and a slider for time.
  function controls(root, frames, step, draw, onKick) {
    const bar = el("div", { className: "dg-controls" });
    root.prepend(bar);
    const kicks = el("div", { className: "dg-kicks", role: "group" }, bar);
    kicks.setAttribute("aria-label", "Kick");
    const play = el("button", { type: "button", className: "dg-play" }, bar);
    const slider = el("input", { type: "range", min: 0, max: frames - 1, value: 0 }, bar);
    slider.setAttribute("aria-label", "Time after the kick");
    const clock = el("output", { className: "dg-clock" }, bar);
    let frame = 0, timer = null;

    const show = (next) => {
      frame = next;
      slider.value = frame;
      clock.textContent = `${frame * step} Myr`;
      slider.setAttribute("aria-valuetext", clock.textContent);
      draw(frame);
    };
    const stop = () => {
      clearInterval(timer);
      timer = null;
      play.textContent = "Play";
    };
    const start = () => {
      stop();
      play.textContent = "Pause";
      timer = setInterval(() => show((frame + 1) % frames), 1000 / FRAMES_PER_SECOND);
    };
    let wanted = !window.matchMedia("(prefers-reduced-motion: reduce)").matches;
    play.addEventListener("click", () => {
      wanted = !timer;
      wanted ? start() : stop();
    });
    slider.addEventListener("input", () => {
      wanted = false;
      stop();
      show(Number(slider.value));
    });
    const buttons = Object.entries(KICKS).map(([name, label]) => {
      const button = el("button", { type: "button", textContent: label }, kicks);
      button.addEventListener("click", () => choose(name));
      return [name, button];
    });
    const choose = (name) => {
      for (const [other, button] of buttons) button.setAttribute("aria-pressed", other === name);
      onKick(name);
      show(frame);
    };
    stop();
    choose("breathing");
    // Play only while the player is on the screen.
    new IntersectionObserver(([entry]) => {
      if (entry.isIntersecting && wanted) start();
      else stop();
    }, { threshold: 0.25 }).observe(root);
    return { show: (next) => { wanted = false; stop(); show(next); } };
  }

  function legend(root, items) {
    const row = el("p", { className: "dg-legend" }, root);
    for (const [label, colour] of items) {
      const item = el("span", {}, row);
      el("i", {}, item).style.background = colour;
      item.append(label);
    }
  }

  // Density in height and velocity for both populations, above the error.
  function spiral(root, data, base) {
    const [, zHigh, nz] = data.phase_z_pc;
    const [, vHigh, nv] = data.phase_v_kms;
    const panels = el("div", { className: "dg-panels" }, root);
    const canvases = Object.keys(POPULATIONS).map((population) => {
      const figure = el("figure", {}, panels);
      el("figcaption", { textContent: `${population === "cold" ? "Cold" : "Hot"} stars: density` }, figure);
      const plot = el("div", { className: "dg-phase" }, figure);
      el("span", { className: "dg-v", textContent: `velocity, −${vHigh} to ${vHigh} km/s` }, plot);
      const canvas = el("canvas", { width: nz * 3, height: nv * 3, role: "img" }, plot);
      canvas.setAttribute("aria-label", `Density of ${population} stars in height and vertical velocity`);
      el("span", { className: "dg-z", textContent: `height, −${zHigh} to ${zHigh} pc` }, figure);
      return [population, canvas];
    });

    const names = Object.keys(KICKS).flatMap((kick) => Object.keys(POPULATIONS).map((p) => `${kick}_${p}`));
    const limit = Math.ceil(Math.max(...names.flatMap((n) => data.errors_kms_per_myr[n].map(Math.abs))) * 10) / 10;
    const times = data.errors_kms_per_myr[names[0]].map((_, i) => i * data.error_step_myr);
    el("p", { className: "dg-title", textContent: "Error in the Jeans estimate at 400 pc, mean velocity subtracted" }, root);
    legend(root, [["Cold", POPULATIONS.cold], ["Hot", POPULATIONS.hot]]);
    const plot = axes(root, {
      height: 240, x: [0, times.at(-1)], y: [-limit, limit],
      xTicks: [0, 200, 400, 600], yTicks: [-limit, -limit / 2, 0, limit / 2, limit],
      xTitle: "Time after the kick (Myr)", yTitle: "Error (km/s/Myr)",
      label: "Error against time in the cold and hot populations",
    });
    const lines = Object.entries(POPULATIONS).map(([p, colour]) => [p, plot.line([0], [0], { stroke: colour })]);
    const cursor = svg("line", { y1: plot.top, y2: plot.bottom, class: "dg-cursor" }, plot.chart);
    const readout = el("p", { className: "dg-readout" }, root);

    const images = {};
    const image = (name) => {
      if (!images[name]) images[name] = el("img", { src: new URL(`animation_${name}.png`, base).href });
      return images[name];
    };
    let kick, current = 0;
    const draw = (frame) => {
      current = frame;
      for (const [population, canvas] of canvases) {
        const atlas = image(`${kick}_${population}`);
        if (!atlas.complete) {
          atlas.addEventListener("load", () => draw(current), { once: true });
          continue;
        }
        const context = canvas.getContext("2d");
        context.clearRect(0, 0, canvas.width, canvas.height);
        const column = frame % data.atlas_columns, row = Math.floor(frame / data.atlas_columns);
        context.drawImage(atlas, column * nz, row * nv, nz, nv, 0, 0, canvas.width, canvas.height);
      }
      const time = frame * data.frame_step_myr;
      cursor.setAttribute("x1", plot.px(time));
      cursor.setAttribute("x2", plot.px(time));
      const index = Math.round(time / data.error_step_myr);
      const [cold, hot] = Object.keys(POPULATIONS).map((p) => data.errors_kms_per_myr[`${kick}_${p}`][index]);
      readout.textContent = `At ${time} Myr: cold ${signed(cold)}, hot ${signed(hot)}, cold minus hot ${signed(cold - hot)} km/s/Myr`;
    };
    const frames = Math.round(times.at(-1) / data.frame_step_myr) + 1;
    const player = controls(root, frames, data.frame_step_myr, draw, (name) => {
      kick = name;
      for (const [p, node] of lines) node.setAttribute("points", plot.points(times, data.errors_kms_per_myr[`${name}_${p}`]));
    });
    // Click the error chart to go to that time.
    plot.chart.addEventListener("click", (event) => {
      const point = new DOMPoint(event.clientX, event.clientY).matrixTransform(plot.chart.getScreenCTM().inverse());
      const share = (point.x - plot.left) / (plot.right - plot.left);
      player.show(Math.round(Math.min(Math.max(share, 0), 1) * (frames - 1)));
    });
  }

  // Number density of cold stars against height.
  function kicks(root, data) {
    const z = data.profile_z_pc;
    el("p", { className: "dg-title", textContent: "Number of cold stars at each height" }, root);
    legend(root, [["After the kick", POPULATIONS.cold], ["Undisturbed", "var(--md-default-fg-color--light)"]]);
    const plot = axes(root, {
      height: 300, x: [z[0], z.at(-1)], y: [0, 1.2],
      xTicks: [-800, -400, 0, 400, 800], yTicks: [0, 0.5, 1],
      xTitle: "Height above the plane (pc)", yTitle: "Density, share of undisturbed peak",
      label: "Number density of cold stars against height, before and after a kick",
    });
    plot.line(z, data.profiles.uniform[0], { class: "dg-still", "stroke-dasharray": "5 4" });
    const moving = plot.line([0], [0], { stroke: POPULATIONS.cold });
    let kick;
    const frames = data.profiles.uniform.length;
    controls(root, frames, data.frame_step_myr, (frame) => {
      moving.setAttribute("points", plot.points(z, data.profiles[kick][frame]));
    }, (name) => { kick = name; });
  }

  const PLAYERS = { spiral, kicks };
  const requests = {};
  for (const root of document.querySelectorAll("[data-player]")) {
    const still = root.querySelector("img");
    if (!still) continue;
    const url = new URL("animation.json", still.src);
    requests[url] ??= fetch(url).then((response) => {
      if (!response.ok) throw new Error(`${response.status} for ${url}`);
      return response.json();
    });
    requests[url].then((data) => {
      root.replaceChildren();
      root.classList.add("dg-player");
      PLAYERS[root.dataset.player](root, data, url);
    }).catch((error) => console.warn("Animation not loaded:", error));
  }
})();
