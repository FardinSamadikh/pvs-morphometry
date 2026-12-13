"use strict";

const element = (id) => document.getElementById(id);
const scene = element("scene");
const mri = element("mri");
const planes = ["axial", "coronal", "sagittal"];
const images = {};
const camera = { yaw: -0.32, pitch: 0.2, zoom: 1 };
const state = { plane: "axial", mode: "object", magnified: false, data: null, current: null };
const palette = [
  [104, 200, 180],
  [200, 216, 120],
  [253, 172, 84],
];
let colorMin,
  colorMax,
  contextOrigin,
  contextBounds,
  cloud,
  clickTargets = [],
  animation = 0;
const unit = (x, u) => (x == null ? "Unavailable" : `${x.toFixed(2)} <small>${u}</small>`);
const clamp = (v, min, max) => Math.min(max, Math.max(min, v));
const label = (s) => s.charAt(0).toUpperCase() + s.slice(1);
const componentLink = () => Number(new URL(location.href).searchParams.get("component"));

function refreshSelect() {
  const group = element("hemisphere").value;
  const choices = state.data.components.filter((c) => group === "All" || group === c.hemisphere);
  element("component").replaceChildren(...choices.map((c) => new Option(`#${c.id} · ${c.hemisphere}`, c.id)));
  return choices;
}

function select(id, historyMode = "push") {
  let c = state.data.components.find((item) => item.id === id);
  if (!c) c = state.data.components[0];
  const hemisphere = element("hemisphere");
  if (hemisphere.value !== "All" && hemisphere.value !== c.hemisphere) hemisphere.value = "All";
  const choices = refreshSelect();
  const i = choices.findIndex((item) => item.id === c.id);
  if (!state.current)
    state.plane = planes.reduce(
      (best, p) => (c.views[p].pixels.length > c.views[best].pixels.length ? p : best),
      "axial",
    );
  state.current = c;
  element("component").value = String(c.id);
  element("previous").disabled = i === 0;
  element("next").disabled = i === choices.length - 1;
  element("volume").innerHTML = unit(c.volumeMm3, "mm³");
  element("maximum").innerHTML = unit(c.maxWidthMm, "mm");
  element("mean").innerHTML =
    c.meanWidthMm == null ? "<small>No skeleton</small>" : unit(c.meanWidthMm, "mm");
  element("skeleton").disabled = !c.skeletonCount;
  if (state.mode === "object") resetCamera();
  if (historyMode && location.protocol !== "file:") {
    const url = new URL(location.href);
    if (Number(url.searchParams.get("component")) !== c.id) {
      url.searchParams.set("component", c.id);
      if (state.mode === "brain") url.searchParams.set("view", "brain");
      else url.searchParams.delete("view");
      history[historyMode === "push" ? "pushState" : "replaceState"](null, "", url);
    }
  }
  updateLabels();
  schedule();
}

function step(delta) {
  const box = element("component");
  const i = box.selectedIndex + delta;
  if (i >= 0 && i < box.length) select(Number(box.options[i].value));
}

function updateLabels() {
  const c = state.current;
  const isObject = state.mode === "object";
  element("object-view").setAttribute("aria-pressed", isObject);
  element("brain-view").setAttribute("aria-pressed", !isObject);
  element("model-label").textContent = isObject ? `Component #${c.id}` : "Cerebral white matter";
  element("model-sub").textContent = isObject
    ? `${c.hemisphere} · ${c.voxelCount} voxels · rank ${c.rank} of ${state.data.components.length}`
    : `${state.data.locator.length} labeled components · selected #${c.id}`;
  element("shape-tools").hidden = !isObject;
  element("gesture").textContent = isObject
    ? "Drag to rotate · scroll to zoom"
    : "Select a gold component · drag to rotate";
  element("color-key").hidden = !isObject || !element("color").checked;
  element("context-key").hidden = isObject;
  element("color-range").textContent = `${colorMin.toFixed(2)}–${colorMax.toFixed(2)} mm`;
  element("plane-label").textContent = `${label(state.plane)} T2`;
  element("slice-label").textContent = `Native slice ${c.views[state.plane].slice}`;
  element("detail").textContent = state.magnified ? "Show whole slice" : "Magnify region";
  element("detail").setAttribute("aria-pressed", state.magnified);
  document
    .querySelectorAll("[data-plane]")
    .forEach((b) => b.setAttribute("aria-pressed", b.dataset.plane === state.plane));
  element("accessible-status").textContent =
    `Component ${c.id}, ${c.hemisphere.toLowerCase()} hemisphere. Volume ${c.volumeMm3.toFixed(2)} cubic millimeters, maximum width ${c.maxWidthMm.toFixed(2)} millimeters. ${c.skeletonCount} skeleton voxels. ${label(state.plane)} slice ${c.views[state.plane].slice}.`;
}

function resetCamera() {
  Object.assign(
    camera,
    state.mode === "object"
      ? { yaw: state.current.startYaw, pitch: 0.23, zoom: 1 }
      : { yaw: -0.52, pitch: 0.22, zoom: 1 },
  );
}

function setMode(mode) {
  state.mode = mode;
  const url = new URL(location.href);
  if (mode === "brain") url.searchParams.set("view", "brain");
  else url.searchParams.delete("view");
  if (location.protocol !== "file:") history.replaceState(null, "", url);
  resetCamera();
  updateLabels();
  schedule();
}

function zoom(factor) {
  camera.zoom = clamp(camera.zoom * factor, 0.45, 4.5);
  schedule();
}

function schedule() {
  if (!state.current || animation) return;
  animation = requestAnimationFrame(() => {
    animation = 0;
    renderModel();
    renderMRI();
  });
}

function surface(canvas) {
  const width = canvas.clientWidth,
    height = canvas.clientHeight;
  const dpr = Math.min(devicePixelRatio || 1, 2);
  if (canvas.width !== Math.round(width * dpr) || canvas.height !== Math.round(height * dpr)) {
    canvas.width = Math.round(width * dpr);
    canvas.height = Math.round(height * dpr);
  }
  const ctx = canvas.getContext("2d");
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.clearRect(0, 0, width, height);
  return { ctx, width, height };
}

function rotation(yaw = camera.yaw, pitch = camera.pitch) {
  const cs = Math.cos(yaw),
    sn = Math.sin(yaw);
  const cp = Math.cos(pitch),
    sp = Math.sin(pitch);
  return ([x, y, z]) => {
    const u = cs * x + sn * y,
      v = -sn * x + cs * y;
    return [u, -(cp * z + sp * v), -cp * v + sp * z];
  };
}

function blendWidth(v) {
  const t = clamp((v - colorMin) / (colorMax - colorMin || 1), 0, 1) * 2;
  const i = Math.min(1, Math.floor(t)),
    alpha = t - i;
  return palette[i].map((v, k) => v * (1 - alpha) + palette[i + 1][k] * alpha);
}

function drawTriangles(ctx, pts, faces, colorAt, envelope = false) {
  const order = faces.map((f, i) => [pts[f[0]][2] + pts[f[1]][2] + pts[f[2]][2], i]);
  order.sort((a, b) => a[0] - b[0]);
  for (const [, i] of order) {
    const f = faces[i],
      a = pts[f[0]],
      b = pts[f[1]],
      c = pts[f[2]];
    const ux = b[0] - a[0],
      uy = b[1] - a[1],
      uz = b[2] - a[2];
    const vx = c[0] - a[0],
      vy = c[1] - a[1],
      vz = c[2] - a[2];
    let nx = uy * vz - uz * vy,
      ny = uz * vx - ux * vz,
      nz = ux * vy - uy * vx;
    if (nz < 0) {
      nx = -nx;
      ny = -ny;
      nz = -nz;
    }
    const norm = Math.hypot(nx, ny, nz) || 1;
    const light = 0.53 + 0.47 * Math.max(0, (-0.36 * nx - 0.42 * ny + 0.83 * nz) / norm);
    const col = colorAt(f);
    const css = col.map((x) => Math.round(x * light)).join(",");
    ctx.fillStyle = envelope ? `rgba(${css},.12)` : `rgb(${css})`;
    ctx.beginPath();
    ctx.moveTo(a[0], a[1]);
    ctx.lineTo(b[0], b[1]);
    ctx.lineTo(c[0], c[1]);
    ctx.closePath();
    ctx.fill();
    if (!envelope) {
      ctx.strokeStyle = ctx.fillStyle;
      ctx.lineWidth = 0.45;
      ctx.stroke();
    }
  }
}

function drawSkeleton(ctx, c, project) {
  const points = c.skeleton.map(project);
  const edges = c.edges;
  // The projection intentionally shows the entire centerline through the surface.
  for (const [color, width] of [
    ["#17342cd4", 3.4],
    ["#fffbee", 1.5],
  ]) {
    ctx.strokeStyle = color;
    ctx.lineWidth = width;
    ctx.lineJoin = "round";
    ctx.lineCap = "round";
    ctx.beginPath();
    for (const [a, b] of edges) {
      ctx.moveTo(points[a][0], points[a][1]);
      ctx.lineTo(points[b][0], points[b][1]);
    }
    ctx.stroke();
  }
  for (const [i, p] of points.entries()) {
    const color = blendWidth(c.skeletonWidths[i]).map(Math.round);
    ctx.fillStyle = element("color").checked ? `rgb(${color.join(",")})` : "#fffbed";
    ctx.strokeStyle = "#365447";
    ctx.lineWidth = 0.6;
    ctx.beginPath();
    ctx.arc(p[0], p[1], 1.8, 0, Math.PI * 2);
    ctx.fill();
    ctx.stroke();
  }
}

function triad(ctx, rotate, w, h) {
  const base = [w - 41, h - 37],
    colors = ["#f7b698", "#a8d9a5", "#87c8ec"];
  const endpoints = [
    [1, 0, 0],
    [0, 1, 0],
    [0, 0, 1],
  ].map(rotate);
  ctx.font = "bold 9px system-ui";
  ctx.textAlign = "center";
  ctx.textBaseline = "middle";
  endpoints.forEach((p, i) => {
    ctx.beginPath();
    ctx.moveTo(...base);
    ctx.lineTo(base[0] + p[0] * 18, base[1] + p[1] * 18);
    ctx.strokeStyle = colors[i];
    ctx.lineWidth = 1.25;
    ctx.stroke();
    ctx.fillStyle = colors[i];
    ctx.fillText("RAS"[i], base[0] + p[0] * 27, base[1] + p[1] * 27);
  });
  ctx.textAlign = "left";
  ctx.textBaseline = "alphabetic";
}

function drawScale(ctx, unitScale, w, h) {
  const candidates = state.mode === "object" ? [0.2, 0.5, 1, 2, 5, 10] : [1, 2, 5, 10, 20, 50, 100];
  const val = candidates.filter((v) => v * unitScale < w * 0.15).pop() || candidates[0];
  const x = w * 0.54 - (val * unitScale) / 2,
    y = h - 17;
  ctx.strokeStyle = "#b6cbc5";
  ctx.fillStyle = "#c9d9d3";
  ctx.lineWidth = 1;
  ctx.beginPath();
  ctx.moveTo(x, y - 3);
  ctx.lineTo(x, y);
  ctx.lineTo(x + val * unitScale, y);
  ctx.lineTo(x + val * unitScale, y - 3);
  ctx.stroke();
  ctx.font = "10px system-ui";
  ctx.textAlign = "center";
  ctx.fillText(val + " mm", x + (val * unitScale) / 2, y - 5);
  ctx.textAlign = "left";
}

function renderModel() {
  const { ctx, width: w, height: h } = surface(scene),
    c = state.current;
  const rotate = rotation(),
    local = state.mode === "object";
  const origin = local ? [0, 0, 0] : contextOrigin;
  const bounds = local ? c.startBounds : contextBounds;
  const scale = Math.min((w * 0.79) / bounds[0], (h * 0.72) / bounds[1]) * camera.zoom;
  const project = (v) => {
    const p = rotate(v.map((value, i) => value - origin[i]));
    return [w / 2 + p[0] * scale, h * 0.51 + p[1] * scale, p[2] * scale];
  };
  clickTargets = [];
  if (local) {
    const gradient = element("color").checked;
    drawTriangles(ctx, c.vertices.map(project), c.faces, (f) =>
      gradient ? blendWidth((c.widths[f[0]] + c.widths[f[1]] + c.widths[f[2]]) / 3) : [111, 200, 184],
    );
    if (element("skeleton").checked) drawSkeleton(ctx, c, project);
    if (element("color").checked) {
      const p = project(c.peak);
      const dx = p[0] > w * 0.65 ? -1 : 1;
      const lx = clamp(p[0] + dx * 24, 53, w - 53),
        ly = clamp(p[1] - 21, 55, h - 43);
      ctx.strokeStyle = "#ffe9aa";
      ctx.lineWidth = 1.3;
      ctx.beginPath();
      ctx.arc(p[0], p[1], 5, 0, Math.PI * 2);
      ctx.stroke();
      ctx.beginPath();
      ctx.moveTo(p[0] + dx * 5, p[1]);
      ctx.lineTo(lx, ly);
      ctx.stroke();
      ctx.font = "bold 11px system-ui";
      ctx.textAlign = dx > 0 ? "left" : "right";
      const txt = `Max ${c.peakWidthMm.toFixed(2)} mm`;
      const tw = ctx.measureText(txt).width,
        tx = dx > 0 ? lx + 3 : lx - 3;
      const bg = dx > 0 ? tx - 2 : tx - tw - 2;
      ctx.fillStyle = "#122a30e8";
      ctx.fillRect(bg, ly - 12, tw + 4, 16);
      ctx.fillStyle = "#fff3c8";
      ctx.fillText(txt, tx, ly);
      ctx.textAlign = "left";
    }
  } else {
    const envelope = state.data.whiteMatter;
    if (envelope)
      drawTriangles(ctx, envelope.vertices.map(project), envelope.faces, () => [126, 176, 179], true);
    const filtered = element("hemisphere").value;
    const eligible = new Set(
      state.data.components
        .filter((component) => filtered === "All" || component.hemisphere === filtered)
        .map((component) => component.id),
    );
    const selectedCloud = [];
    const otherCloud = [];
    const retainedCloud = [];
    for (const component of cloud) {
      const projected = component.points.map(project);
      const chosen = component.id === c.id,
        valid = eligible.has(component.id);
      (chosen ? selectedCloud : valid ? retainedCloud : otherCloud).push(...projected);
      if (valid)
        for (const p of projected) clickTargets.push({ id: component.id, x: p[0], y: p[1], z: p[2] });
    }
    // Footprints project the actual sampled 0.8-mm voxels on their native grid.
    for (const [samples, color, mult] of [
      [otherCloud, "#93b8b58c", 0.55],
      [retainedCloud, "#edb15f", 0.64],
      [selectedCloud, "#fff1ad", 0.8],
    ]) {
      ctx.fillStyle = color;
      const rad = Math.max(0.7, scale * state.data.voxelSpacing[0] * mult);
      for (const p of samples) {
        ctx.fillRect(p[0] - rad, p[1] - rad, 2 * rad, 2 * rad);
      }
    }
    const target = project(c.centroidRasMm);
    ctx.beginPath();
    ctx.arc(target[0], target[1], 8, 0, Math.PI * 2);
    ctx.strokeStyle = "#fff4b9";
    ctx.lineWidth = 1.7;
    ctx.stroke();
  }
  drawScale(ctx, scale, w, h);
  triad(ctx, rotate, w, h);
}

function fitRect(sx, sy, sw, sh, x, y, w, h) {
  const k = Math.min(w / sw, h / sh);
  return { sx, sy, sw, sh, x: x + (w - sw * k) / 2, y: y + (h - sh * k) / 2, w: sw * k, h: sh * k, k };
}

function renderMRI() {
  const { ctx, width: w, height: h } = surface(mri);
  const v = state.current.views[state.plane],
    [tx, ty, tw, th] = v.tile;
  const mark = element("overlay").checked,
    sprite = images[state.plane];
  const full = !state.magnified,
    padding = 10,
    availH = h - 62;
  const inset = Math.min(w * 0.275, h * 0.35);
  const panel = full
    ? fitRect(0, 0, tw, th, padding, 39, w - inset - 3 * padding, availH)
    : fitRect(...v.zoom, padding, 38, w - 2 * padding, availH);
  function show(rect) {
    const { sx, sy, sw, sh, x, y, w: dw, h: dh, k } = rect;
    ctx.imageSmoothingEnabled = false;
    ctx.drawImage(sprite, tx + sx, ty + sy, sw, sh, x, y, dw, dh);
    if (!mark) return;
    ctx.save();
    ctx.beginPath();
    ctx.rect(x, y, dw, dh);
    ctx.clip();
    ctx.fillStyle = "#f5bc4ea8";
    for (const [px, py] of v.pixels) ctx.fillRect(x + (px - sx) * k, y + (py - sy) * k, k + 0.08, k + 0.08);
    ctx.restore();
  }
  show(panel);
  if (full) {
    const [px, py] = v.point,
      ax = panel.x + px * panel.k,
      ay = panel.y + py * panel.k;
    const zoom = fitRect(...v.zoom, w - inset - padding, (h - inset) * 0.54, inset, inset);
    ctx.strokeStyle = "#f0c16f";
    ctx.lineWidth = 1;
    ctx.setLineDash([2, 3]);
    ctx.beginPath();
    ctx.moveTo(ax, ay);
    ctx.lineTo(zoom.x, zoom.y + zoom.h / 2);
    ctx.stroke();
    ctx.setLineDash([]);
    show(zoom);
    ctx.strokeStyle = "#b7a785";
    ctx.strokeRect(zoom.x, zoom.y, zoom.w, zoom.h);
    ctx.fillStyle = "#d5ded7";
    ctx.font = "10px system-ui";
    ctx.fillText("Native detail", zoom.x, zoom.y - 6);
    const delta = 4.2;
    ctx.strokeStyle = "#f5c36e";
    ctx.lineWidth = 1.3;
    ctx.beginPath();
    ctx.arc(ax, ay, delta, 0, Math.PI * 2);
    ctx.stroke();
  }
  const horizontal = state.plane === "sagittal" ? ["P", "A"] : ["L", "R"];
  const vertical = state.plane === "axial" ? ["A", "P"] : ["S", "I"];
  ctx.font = "bold 10px system-ui";
  ctx.fillStyle = "#f8faf5";
  ctx.textAlign = "center";
  ctx.shadowColor = "#000";
  ctx.shadowBlur = 3;
  ctx.fillText(horizontal[0], panel.x + 7, panel.y + panel.h / 2);
  ctx.fillText(horizontal[1], panel.x + panel.w - 7, panel.y + panel.h / 2);
  ctx.fillText(vertical[0], panel.x + panel.w / 2, panel.y + 12);
  ctx.fillText(vertical[1], panel.x + panel.w / 2, panel.y + panel.h - 4);
  ctx.shadowBlur = 0;
  ctx.textAlign = "left";
}

function pick(x, y) {
  const options = clickTargets
    .map((k) => ({ ...k, d: Math.hypot(k.x - x, k.y - y) }))
    .filter((k) => k.d <= 10)
    .sort((a, b) => a.d - b.d || b.z - a.z);
  if (options.length) select(options[0].id);
}
const pointers = new Map();
let dragStart = null,
  moved = false,
  lastPinch = 0;
function pinchDistance() {
  const [a, b] = pointers.values();
  return Math.hypot(a.x - b.x, a.y - b.y);
}
scene.addEventListener("pointerdown", (e) => {
  if (!state.current || e.button !== 0) return;
  scene.setPointerCapture(e.pointerId);
  pointers.set(e.pointerId, { x: e.clientX, y: e.clientY });
  if (pointers.size === 1) {
    dragStart = [e.clientX, e.clientY];
    moved = false;
  } else if (pointers.size === 2) {
    moved = true;
    lastPinch = pinchDistance();
  }
});
scene.addEventListener("pointermove", (e) => {
  const prev = pointers.get(e.pointerId);
  if (!prev) return;
  pointers.set(e.pointerId, { x: e.clientX, y: e.clientY });
  if (pointers.size === 2) {
    const d = pinchDistance();
    if (lastPinch > 0 && d > 0) zoom(d / lastPinch);
    lastPinch = d;
    return;
  }
  if (dragStart && Math.hypot(e.clientX - dragStart[0], e.clientY - dragStart[1]) > 3) moved = true;
  camera.yaw += (e.clientX - prev.x) * 0.012;
  camera.pitch = clamp(camera.pitch - (e.clientY - prev.y) * 0.012, -1.55, 1.55);
  schedule();
});
scene.addEventListener("pointerup", (e) => {
  if (!pointers.has(e.pointerId)) return;
  if (pointers.size === 1 && !moved && state.mode === "brain") {
    const b = scene.getBoundingClientRect();
    pick(e.clientX - b.left, e.clientY - b.top);
  }
  pointers.delete(e.pointerId);
  if (!pointers.size) dragStart = null;
});
scene.addEventListener("pointercancel", (e) => {
  pointers.delete(e.pointerId);
  moved = true;
});
scene.addEventListener(
  "wheel",
  (e) => {
    if (state.current) {
      e.preventDefault();
      zoom(Math.exp(-clamp(e.deltaY, -100, 100) * 0.003));
    }
  },
  { passive: false },
);
scene.addEventListener("keydown", (e) => {
  if (!state.current) return;
  const commands = {
    ArrowLeft: () => (camera.yaw -= 0.13),
    ArrowRight: () => (camera.yaw += 0.13),
    ArrowUp: () => (camera.pitch = clamp(camera.pitch + 0.13, -1.55, 1.55)),
    ArrowDown: () => (camera.pitch = clamp(camera.pitch - 0.13, -1.55, 1.55)),
    Home: resetCamera,
    "+": () => zoom(1.2),
    "=": () => zoom(1.2),
    "-": () => zoom(1 / 1.2),
  };
  if (commands[e.key]) {
    e.preventDefault();
    commands[e.key]();
    schedule();
  }
});

element("component").onchange = (e) => select(Number(e.target.value));
element("previous").onclick = () => step(-1);
element("next").onclick = () => step(1);
element("hemisphere").onchange = () => {
  const options = refreshSelect();
  select(options.some((c) => c.id === state.current.id) ? state.current.id : options[0].id);
};
element("object-view").onclick = () => setMode("object");
element("brain-view").onclick = () => setMode("brain");
element("reset").onclick = () => {
  resetCamera();
  schedule();
};
element("zoom-in").onclick = () => zoom(1.25);
element("zoom-out").onclick = () => zoom(0.8);
for (const id of ["overlay", "color", "skeleton"])
  element(id).onchange = () => {
    updateLabels();
    schedule();
  };
element("detail").onclick = () => {
  state.magnified = !state.magnified;
  updateLabels();
  schedule();
};
document.querySelectorAll("[data-plane]").forEach(
  (b) =>
    (b.onclick = () => {
      state.plane = b.dataset.plane;
      updateLabels();
      schedule();
    }),
);
window.addEventListener("popstate", () => {
  if (!state.data) return;
  state.mode = new URL(location.href).searchParams.get("view") === "brain" ? "brain" : "object";
  select(componentLink(), false);
  resetCamera();
  schedule();
});
window.addEventListener("resize", schedule);

async function loadViewer() {
  try {
    const embedded = document.getElementById("embedded-scan");
    const bundle = embedded ? JSON.parse(embedded.textContent) : null;
    let data;
    if (bundle) {
      data = bundle.components;
    } else {
      const response = await fetch("data/components.json");
      if (!response.ok) throw new Error("Component data unavailable");
      data = await response.json();
    }
    await Promise.all(
      planes.map(async (p) => {
        const image = new Image();
        image.src = bundle ? bundle.images[p] : "data/" + p + ".png";
        await image.decode();
        images[p] = image;
      }),
    );
    const widths = data.components.flatMap((c) => c.voxelWidths);
    colorMin = widths.reduce((a, b) => Math.min(a, b), Infinity);
    colorMax = widths.reduce((a, b) => Math.max(a, b), -Infinity);
    const context = data.whiteMatter?.vertices || data.locator.map((dot) => dot.center);
    const limits = [0, 1, 2].map((i) =>
      context.reduce(([lo, hi], v) => [Math.min(lo, v[i]), Math.max(hi, v[i])], [Infinity, -Infinity]),
    );
    contextOrigin = limits.map(([lo, hi]) => (lo + hi) / 2);
    const frame = (vectors, rot) => {
      const projected = vectors.map(rot);
      return [0, 1].map((i) => 2 * projected.reduce((r, p) => Math.max(r, Math.abs(p[i])), 0));
    };
    contextBounds = frame(
      context.map((v) => v.map((x, i) => x - contextOrigin[i])),
      rotation(-0.52, 0.22),
    );
    for (const c of data.components) {
      const farthest = (p) =>
        c.vertices.reduce(
          (best, v) => {
            const d = v.reduce((sum, k, i) => sum + (k - p[i]) ** 2, 0);
            return d > best.d ? { d, v } : best;
          },
          { d: -1, v: p },
        ).v;
      const a = farthest(c.vertices[0]),
        b = farthest(a);
      // A lateral starting view shows the long axis while preserving RAS coordinates.
      let yaw = Math.atan2(b[1] - a[1], b[0] - a[0]);
      if (Math.cos(yaw) < 0) yaw += Math.PI;
      c.startYaw = yaw + 0.17;
      c.startBounds = frame(c.vertices, rotation(c.startYaw, 0.23));
    }
    const nativeToRas = ([i, j, k]) =>
      data.affine.slice(0, 3).map((row) => row[0] * i + row[1] * j + row[2] * k + row[3]);
    cloud = data.locator.map((component) => ({
      id: component.id,
      points: component.voxels.map(nativeToRas),
    }));
    element("selection-stats").textContent =
      `${data.groups.retained} selectable components met this scan’s bilateral 90th-percentile volume cutoff of ` +
      `${data.groups.cutoffMm3.toFixed(2)} mm³`;
    state.data = data;
    element("loading").hidden = true;
    element("viewer").hidden = false;
    if (!componentLink() || new URL(location.href).searchParams.get("view") === "brain") {
      state.mode = "brain";
      resetCamera();
    }
    select(componentLink(), "replace");
    if ("ResizeObserver" in window) new ResizeObserver(schedule).observe(element("viewer"));
  } catch (error) {
    element("loading").textContent = "The viewer could not load the scan assets. ";
    const link = document.createElement("a");
    link.href = "https://github.com/FardinSamadikh/pvs-morphometry/blob/main/walkthrough/acquired/README.md";
    link.textContent = "Open the acquired MRI figures and measurements.";
    element("loading").append(link);
    console.error(error);
  }
}
loadViewer();
