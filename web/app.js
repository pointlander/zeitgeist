const canvas = document.getElementById("view");
const ctx = canvas.getContext("2d", { alpha: false });
const panel = document.getElementById("panel");

const ui = {
  t: document.getElementById("stat-t"),
  c: document.getElementById("stat-c"),
  m: document.getElementById("stat-m"),
  k: document.getElementById("stat-k"),
  n: document.getElementById("n"),
  g: document.getElementById("g"),
  d: document.getElementById("d"),
  speed: document.getElementById("speed"),
  nVal: document.getElementById("n-val"),
  gVal: document.getElementById("g-val"),
  dVal: document.getElementById("d-val"),
  speedVal: document.getElementById("speed-val"),
  pause: document.getElementById("pause"),
  reset: document.getElementById("reset"),
  edges: document.getElementById("edges"),
  trails: document.getElementById("trails"),
  spectrum: document.getElementById("spectrum"),
  inspect: document.getElementById("inspect"),
  link: document.getElementById("link"),
};

const TAU = Math.PI * 2;
let state = null;
let synced = false;
let showEdges = true;
let showTrails = true;
let selected = -1;
let hover = -1;
const trails = [];
const flashes = [];
let prevLast = null;
let prevT = 0;

const params = new URLSearchParams(location.search);
const shot = params.get("shot");
const preselect = params.get("select");
let didPreselect = false;
document.getElementById("gate").src = shot ? `/warmup?sec=${encodeURIComponent(shot)}` : "/warmup?sec=0";
window.addEventListener("error", (ev) => { window.__err = ev.message; });

let postChain = Promise.resolve();
function post(body) {
  postChain = postChain.then(() => fetch("/cmd", {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(body),
  }).catch(() => {}));
  return postChain;
}

function connect() {
  const es = new EventSource("/events");
  es.onopen = () => { ui.link.textContent = "live"; };
  es.onerror = () => { ui.link.textContent = "reconnecting"; };
  es.onmessage = (ev) => {
    const next = JSON.parse(ev.data);
    adopt(next);
  };
}

function adopt(next) {
  if (!state || next.n !== state.n || next.t < prevT - 1e-6 || next.seed !== state.seed) {
    trails.length = 0;
    flashes.length = 0;
    prevLast = null;
    if (selected >= next.n) selected = -1;
    buildSpectrum(next.n);
  }
  noteCollisions(next);
  if (!didPreselect && preselect !== null) {
    const i = Number(preselect);
    if (i >= 0 && i < next.n) selected = i;
    didPreselect = true;
  }
  state = next;
  prevT = next.t;
  if (!synced) {
    synced = true;
    ui.n.value = String(next.n);
    ui.g.value = String(next.g);
    ui.d.value = String(next.damping);
    ui.speed.value = String(next.speed);
    paintSliderLabels();
  }
  ui.pause.setAttribute("aria-pressed", next.paused ? "true" : "false");
  ui.pause.textContent = next.paused ? "Resume" : "Pause";
  rememberTrails(next);
}

function noteCollisions(next) {
  if (!prevLast || !state || prevLast.length !== next.last.length) {
    prevLast = next.last.slice();
    return;
  }
  const n = next.n;
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      const k = tri(n, i, j);
      const prevAge = prevT - prevLast[k];
      const age = next.t - next.last[k];
      if (prevAge > 0.08 && age < prevAge * 0.5) {
        const a = next.bodies[i];
        const b = next.bodies[j];
        const dx = b.x - a.x;
        const dy = b.y - a.y;
        const dist = Math.hypot(dx, dy) || 1;
        const t = a.r / (a.r + b.r);
        flashes.push({
          x: a.x + dx * t,
          y: a.y + dy * t,
          born: performance.now(),
        });
      }
    }
  }
  prevLast = next.last.slice();
  if (flashes.length > 80) flashes.splice(0, flashes.length - 80);
}

function rememberTrails(next) {
  for (let i = 0; i < next.n; i++) {
    if (!trails[i]) trails[i] = [];
    const b = next.bodies[i];
    const path = trails[i];
    const last = path[path.length - 1];
    if (!last || Math.hypot(last.x - b.x, last.y - b.y) > 0.0015) {
      path.push({ x: b.x, y: b.y });
      if (path.length > 42) path.shift();
    }
  }
  trails.length = next.n;
}

function buildSpectrum(n) {
  ui.spectrum.replaceChildren();
  for (let i = 0; i < n; i++) {
    const bar = document.createElement("button");
    bar.type = "button";
    bar.className = "bar";
    bar.title = "body " + i;
    bar.addEventListener("click", () => {
      selected = selected === i ? -1 : i;
    });
    ui.spectrum.appendChild(bar);
  }
}

function tri(n, i, j) {
  if (i > j) [i, j] = [j, i];
  return (i * (2 * n - i - 1)) / 2 + (j - i - 1);
}

function massColor(rel) {
  // The steady mass ratio is modest, so the ramp is steep around the mean.
  const stops = [
    { t: 0.72, c: [88, 138, 255] },
    { t: 1, c: [214, 230, 224] },
    { t: 1.28, c: [240, 186, 92] },
    { t: 1.9, c: [255, 248, 236] },
  ];
  const x = Math.max(rel, stops[0].t);
  if (x <= stops[0].t) return stops[0].c;
  for (let i = 1; i < stops.length; i++) {
    if (x <= stops[i].t) {
      const span = Math.log(stops[i].t) - Math.log(stops[i - 1].t);
      const u = (Math.log(x) - Math.log(stops[i - 1].t)) / span;
      return mix(stops[i - 1].c, stops[i].c, u);
    }
  }
  return stops[stops.length - 1].c;
}

function mix(a, b, u) {
  return [
    a[0] + (b[0] - a[0]) * u,
    a[1] + (b[1] - a[1]) * u,
    a[2] + (b[2] - a[2]) * u,
  ];
}

function rgba(c, a) {
  return `rgba(${c[0] | 0},${c[1] | 0},${c[2] | 0},${a})`;
}

function formatTime(t) {
  if (t < 60) return t.toFixed(1) + " s";
  const m = Math.floor(t / 60);
  const s = t - m * 60;
  return m + ":" + String(Math.floor(s)).padStart(2, "0");
}

function paintSliderLabels() {
  ui.nVal.textContent = ui.n.value;
  ui.gVal.textContent = Number(ui.g.value).toFixed(3);
  ui.dVal.textContent = Number(ui.d.value).toFixed(2);
  const speed = Number(ui.speed.value);
  ui.speedVal.textContent = (Math.abs(speed - Math.round(speed)) < 0.001
    ? String(Math.round(speed))
    : speed.toFixed(2)) + "×";
}

function paintStats() {
  if (!state) return;
  ui.t.textContent = formatTime(state.t);
  ui.c.textContent = state.collisions.toLocaleString();
  let lo = Infinity;
  let hi = -Infinity;
  for (const b of state.bodies) {
    if (b.m < lo) lo = b.m;
    if (b.m > hi) hi = b.m;
  }
  const mean = 1 / state.n;
  ui.m.textContent = (lo / mean).toFixed(2) + "–" + (hi / mean).toFixed(2) + "×";
  ui.k.textContent = state.ke.toFixed(3);
  const bars = ui.spectrum.children;
  for (let i = 0; i < state.n; i++) {
    const rel = state.bodies[i].m * state.n;
    const bar = bars[i];
    if (!bar) continue;
    const h = Math.max(4, Math.min(64, 18 * Math.sqrt(rel)));
    bar.style.height = h + "px";
    bar.style.background = rgba(massColor(rel), 1);
    bar.setAttribute("aria-pressed", selected === i ? "true" : "false");
    bar.title = "body " + i + "  mass " + state.bodies[i].m.toFixed(4);
  }
  paintInspect();
}

function paintInspect() {
  const i = selected >= 0 ? selected : hover;
  if (i < 0 || !state || !state.bodies[i]) {
    ui.inspect.textContent = "Drag inside the ring to attract. Shift-drag to repel. Click a gaussian to read its edges.";
    return;
  }
  const b = state.bodies[i];
  const rel = b.m * state.n;
  const ties = [];
  for (let j = 0; j < state.n; j++) {
    if (j === i) continue;
    ties.push({ j, age: state.t - state.last[tri(state.n, i, j)] });
  }
  ties.sort((p, q) => q.age - p.age);
  const fmt = (e) => "#" + e.j + " " + e.age.toFixed(1) + "s";
  const oldest = ties.slice(0, 3).map(fmt).join("  ");
  const newest = ties.slice(-3).reverse().map(fmt).join("  ");
  const speed = Math.hypot(b.vx, b.vy);
  ui.inspect.textContent =
    "body " + i +
    "   mass " + b.m.toFixed(4) + "  (" + rel.toFixed(2) + "× mean)" +
    "   speed " + speed.toFixed(3) +
    "\noldest  " + oldest +
    "\nnewest  " + newest;
}

let tuneTimer = 0;
function sendTune() {
  paintSliderLabels();
  clearTimeout(tuneTimer);
  tuneTimer = setTimeout(() => {
    synced = true;
    post({
      op: "tune",
      g: Number(ui.g.value),
      damping: Number(ui.d.value),
      speed: Number(ui.speed.value),
    });
  }, 40);
}

ui.g.addEventListener("input", sendTune);
ui.d.addEventListener("input", sendTune);
ui.speed.addEventListener("input", sendTune);
ui.n.addEventListener("input", () => { ui.nVal.textContent = ui.n.value; });
ui.n.addEventListener("change", () => {
  synced = false;
  post({ op: "reset", n: Number(ui.n.value) });
});
ui.pause.addEventListener("click", () => {
  if (!state) return;
  post({ op: "paused", paused: !state.paused });
});
ui.reset.addEventListener("click", () => {
  synced = false;
  post({ op: "reset", n: Number(ui.n.value) });
});
ui.edges.addEventListener("click", () => {
  showEdges = !showEdges;
  ui.edges.setAttribute("aria-pressed", showEdges ? "true" : "false");
});
ui.trails.addEventListener("click", () => {
  showTrails = !showTrails;
  ui.trails.setAttribute("aria-pressed", showTrails ? "true" : "false");
});

window.addEventListener("keydown", (e) => {
  if (e.code === "Space") {
    e.preventDefault();
    ui.pause.click();
  } else if (e.code === "KeyR") {
    ui.reset.click();
  } else if (e.code === "KeyE") {
    ui.edges.click();
  } else if (e.code === "KeyT") {
    ui.trails.click();
  } else if (e.code === "Escape") {
    selected = -1;
  }
});

let cam = { ox: 0, oy: 0, scale: 1, dpr: 1 };

function layout() {
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  const cssW = window.innerWidth;
  const cssH = window.innerHeight;
  const pw = Math.max(1, Math.floor(cssW * dpr));
  const ph = Math.max(1, Math.floor(cssH * dpr));
  if (canvas.width !== pw || canvas.height !== ph) {
    canvas.width = pw;
    canvas.height = ph;
  }
  const narrow = window.matchMedia("(max-width: 860px)").matches;
  const rect = panel.getBoundingClientRect();
  let left = 0;
  let right = cssW;
  let top = 0;
  let bottom = cssH;
  if (narrow) bottom = Math.max(120, rect.top);
  else left = Math.min(cssW * 0.45, rect.right);
  const aw = Math.max(80, right - left);
  const ah = Math.max(80, bottom - top);
  // Leave room for the rim glow of a body sitting on the boundary.
  const margin = narrow ? 46 : 56;
  const rad = Math.max(40, Math.min(aw, ah) / 2 - margin);
  cam = {
    dpr,
    scale: rad,
    ox: (left + right) / 2 * dpr,
    oy: (top + bottom) / 2 * dpr,
  };
}

function worldToScreen(x, y) {
  return [cam.ox + x * cam.scale * cam.dpr, cam.oy - y * cam.scale * cam.dpr];
}

function screenToWorld(sx, sy) {
  const dpr = cam.dpr;
  return {
    x: (sx * dpr - cam.ox) / (cam.scale * dpr),
    y: -((sy * dpr - cam.oy) / (cam.scale * dpr)),
  };
}

function nearest(wx, wy) {
  if (!state) return -1;
  let best = -1;
  let bestD = 0.08;
  for (let i = 0; i < state.n; i++) {
    const b = state.bodies[i];
    const d = Math.hypot(b.x - wx, b.y - wy);
    const reach = Math.max(2.2 * b.r, bestD);
    if (d <= reach && (best < 0 || d < bestD)) {
      best = i;
      bestD = d;
    }
  }
  return best;
}

let pointerTimer = 0;
let pointerQueued = null;
let drag = null;

function flushPointer() {
  pointerTimer = 0;
  if (pointerQueued) {
    const q = pointerQueued;
    pointerQueued = null;
    post(q);
  }
}

function queuePointer(p, immediate) {
  pointerQueued = p;
  if (immediate) {
    clearTimeout(pointerTimer);
    flushPointer();
    return;
  }
  if (pointerTimer) return;
  pointerTimer = setTimeout(flushPointer, 32);
}

canvas.addEventListener("contextmenu", (e) => e.preventDefault());
canvas.addEventListener("pointerdown", (e) => {
  canvas.setPointerCapture(e.pointerId);
  const w = screenToWorld(e.clientX, e.clientY);
  drag = {
    id: e.pointerId,
    x: e.clientX,
    y: e.clientY,
    mode: e.button === 2 || e.shiftKey ? -1 : 1,
    moved: false,
    hit: nearest(w.x, w.y),
  };
});
canvas.addEventListener("pointermove", (e) => {
  const w = screenToWorld(e.clientX, e.clientY);
  hover = nearest(w.x, w.y);
  canvas.style.cursor = hover >= 0 ? "pointer" : "crosshair";
  if (!drag || e.pointerId !== drag.id) return;
  if (!drag.moved && Math.hypot(e.clientX - drag.x, e.clientY - drag.y) < 5) return;
  drag.moved = true;
  queuePointer({ op: "pointer", active: true, x: w.x, y: w.y, mode: drag.mode }, false);
});
function endPointer(e) {
  if (!drag || (e && e.pointerId !== undefined && e.pointerId !== drag.id)) return;
  if (!drag.moved && drag.hit >= 0 && drag.mode > 0) {
    selected = selected === drag.hit ? -1 : drag.hit;
  }
  drag = null;
  queuePointer({ op: "pointer", active: false, x: 0, y: 0, mode: 0 }, true);
}
window.addEventListener("pointerup", endPointer);
window.addEventListener("pointercancel", endPointer);

function draw() {
  layout();
  const w = canvas.width;
  const h = canvas.height;
  const bg = ctx.createRadialGradient(cam.ox, cam.oy, cam.scale * 0.2, cam.ox, cam.oy, Math.max(w, h) * 0.75);
  bg.addColorStop(0, "#141820");
  bg.addColorStop(1, "#07080c");
  ctx.fillStyle = bg;
  ctx.fillRect(0, 0, w, h);

  const ring = cam.scale * cam.dpr;
  ctx.beginPath();
  ctx.rect(0, 0, w, h);
  ctx.arc(cam.ox, cam.oy, ring, 0, TAU, true);
  ctx.fillStyle = "rgba(0,0,0,0.38)";
  ctx.fill("evenodd");

  ctx.beginPath();
  ctx.arc(cam.ox, cam.oy, ring, 0, TAU);
  ctx.strokeStyle = state && state.paused ? "rgba(226,196,138,0.7)" : "rgba(255,255,255,0.18)";
  ctx.lineWidth = state && state.paused ? 2 : 1.25;
  ctx.stroke();

  if (state) {
    if (showTrails) drawTrails();
    if (showEdges) drawMesh();
    drawFlashes();
    drawGaussians();
  }
  if (window.__err) {
    ctx.font = `${14 * cam.dpr}px sans-serif`;
    ctx.fillStyle = "#ffb4a8";
    ctx.fillText(window.__err, 16 * cam.dpr, 28 * cam.dpr);
  }
  paintStats();
  requestAnimationFrame(draw);
}

function drawTrails() {
  ctx.lineCap = "round";
  for (let i = 0; i < state.n; i++) {
    const path = trails[i];
    if (!path || path.length < 2) continue;
    const rel = state.bodies[i].m * state.n;
    const col = massColor(rel);
    for (let k = 1; k < path.length; k++) {
      const a = worldToScreen(path[k - 1].x, path[k - 1].y);
      const b = worldToScreen(path[k].x, path[k].y);
      const u = k / path.length;
      ctx.beginPath();
      ctx.moveTo(a[0], a[1]);
      ctx.lineTo(b[0], b[1]);
      ctx.strokeStyle = rgba(col, 0.02 + 0.16 * u);
      ctx.lineWidth = 1.4 * cam.dpr;
      ctx.stroke();
    }
  }
}

function drawMesh() {
  const n = state.n;
  const tris = state.tris || [];
  const focus = selected >= 0 ? selected : hover;
  let maxAge = 0;
  for (let k = 0; k < state.last.length; k++) {
    const age = state.t - state.last[k];
    if (age > maxAge) maxAge = age;
  }
  if (maxAge < 1e-4) maxAge = 1;
  ctx.lineCap = "round";
  ctx.lineJoin = "round";
  const seen = new Set();
  const stroke = (i, j) => {
    const a = Math.min(i, j);
    const b = Math.max(i, j);
    const key = a * n + b;
    if (seen.has(key)) return;
    seen.add(key);
    const age = state.t - state.last[tri(n, a, b)];
    const u = Math.max(0, age / maxAge);
    const incident = focus >= 0 && (a === focus || b === focus);
    const p = worldToScreen(state.bodies[a].x, state.bodies[a].y);
    const q = worldToScreen(state.bodies[b].x, state.bodies[b].y);
    const alpha = incident ? 0.35 + 0.6 * u : 0.18 + 0.45 * u;
    const col = incident ? [232, 210, 170] : [186, 206, 230];
    ctx.beginPath();
    ctx.moveTo(p[0], p[1]);
    ctx.lineTo(q[0], q[1]);
    ctx.strokeStyle = rgba(col, alpha);
    ctx.lineWidth = (incident ? 1.3 + 1.5 * u : 0.8 + 0.7 * u) * cam.dpr;
    ctx.stroke();
  };
  for (let t = 0; t + 2 < tris.length; t += 3) {
    const vs = [tris[t], tris[t + 1], tris[t + 2]];
    if (vs.some((v) => v < 0 || v >= n)) continue;
    const p0 = worldToScreen(state.bodies[vs[0]].x, state.bodies[vs[0]].y);
    const p1 = worldToScreen(state.bodies[vs[1]].x, state.bodies[vs[1]].y);
    const p2 = worldToScreen(state.bodies[vs[2]].x, state.bodies[vs[2]].y);
    ctx.beginPath();
    ctx.moveTo(p0[0], p0[1]);
    ctx.lineTo(p1[0], p1[1]);
    ctx.lineTo(p2[0], p2[1]);
    ctx.closePath();
    ctx.fillStyle = "rgba(186,206,230,0.045)";
    ctx.fill();
    stroke(vs[0], vs[1]);
    stroke(vs[1], vs[2]);
    stroke(vs[2], vs[0]);
  }
  const links = state.links || [];
  for (let k = 0; k + 1 < links.length; k += 2) {
    const a = links[k];
    const b = links[k + 1];
    if (a < 0 || b < 0 || a >= n || b >= n) continue;
    stroke(a, b);
  }
  if (tris.length < 3 && links.length < 2 && n === 2) stroke(0, 1);
}

function drawFlashes() {
  const now = performance.now();
  for (let i = flashes.length - 1; i >= 0; i--) {
    const f = flashes[i];
    const u = (now - f.born) / 420;
    if (u >= 1) {
      flashes.splice(i, 1);
      continue;
    }
    const [sx, sy] = worldToScreen(f.x, f.y);
    ctx.beginPath();
    ctx.arc(sx, sy, (8 + 46 * u) * cam.dpr, 0, TAU);
    ctx.strokeStyle = `rgba(255,244,220,${(1 - u) * 0.8})`;
    ctx.lineWidth = (2.2 * (1 - u) + 0.4) * cam.dpr;
    ctx.stroke();
  }
}

function drawGaussians() {
  const order = state.bodies.map((_, i) => i).sort((a, b) => state.bodies[a].m - state.bodies[b].m);
  ctx.globalCompositeOperation = "lighter";
  for (const i of order) {
    const b = state.bodies[i];
    const [sx, sy] = worldToScreen(b.x, b.y);
    const sigma = Math.max(1.5, b.r * cam.scale * cam.dpr);
    const extent = sigma * 3.2;
    const col = massColor(b.m * state.n);
    const g = ctx.createRadialGradient(sx, sy, 0, sx, sy, extent);
    const sigmas = [0, 0.45, 0.9, 1.4, 2.0, 2.6, 3.2];
    for (const s of sigmas) {
      g.addColorStop(s / 3.2, rgba(col, 0.72 * Math.exp(-0.5 * s * s)));
    }
    ctx.fillStyle = g;
    ctx.beginPath();
    ctx.arc(sx, sy, extent, 0, TAU);
    ctx.fill();
  }
  ctx.globalCompositeOperation = "source-over";
  for (const i of order) {
    const b = state.bodies[i];
    const [sx, sy] = worldToScreen(b.x, b.y);
    const sigma = Math.max(1.5, b.r * cam.scale * cam.dpr);
    if (i === selected) {
      ctx.beginPath();
      ctx.arc(sx, sy, sigma, 0, TAU);
      ctx.strokeStyle = "rgba(255,255,255,0.9)";
      ctx.lineWidth = Math.max(1, cam.dpr);
      ctx.stroke();
    }
    const sp = Math.hypot(b.vx, b.vy);
    if (sp > 0.01) {
      const [ex, ey] = worldToScreen(b.x + b.vx * 0.28, b.y + b.vy * 0.28);
      ctx.beginPath();
      ctx.moveTo(sx, sy);
      ctx.lineTo(ex, ey);
      ctx.strokeStyle = "rgba(255,255,255,0.38)";
      ctx.lineWidth = Math.max(1, cam.dpr);
      ctx.stroke();
    }
  }
}

window.addEventListener("resize", layout);
connect();
requestAnimationFrame(draw);
