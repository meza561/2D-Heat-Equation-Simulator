document.getElementById('yr').textContent = new Date().getFullYear();

// Heat equation, rendered once Projects is first opened
let eqDone = false;
function renderEq() {
  if (eqDone || typeof katex === 'undefined') return;
  try {
    katex.render(String.raw`\frac{\partial u}{\partial t} = \alpha\left(\frac{\partial^2 u}{\partial x^2} + \frac{\partial^2 u}{\partial y^2}\right)`,
      document.getElementById('heat-eq'), { displayMode: true, throwOnError: false });
    eqDone = true;
  } catch (e) {}
}

// Green-scale 2D heat diffusion preview (explicit FTCS), runs only while Projects is open
const heat = (function () {
  const cv = document.getElementById('heat');
  const ctx = cv.getContext('2d');
  const W = cv.width, H = cv.height;
  let u = new Float32Array(W * H), v = new Float32Array(W * H);
  const img = ctx.createImageData(W, H);
  const r = 0.22; // alpha*dt/dx^2, stable for r <= 0.25
  let running = false, frame = 0;
  const reduce = window.matchMedia('(prefers-reduced-motion: reduce)').matches;

  function addSource() {
    const cx = Math.round(8 + Math.random() * (W - 16)), cy = Math.round(8 + Math.random() * (H - 16));
    for (let y = -5; y <= 5; y++) for (let x = -5; x <= 5; x++)
      if (x * x + y * y <= 25) u[(cy + y) * W + cx + x] = 1;
  }
  function step() {
    for (let y = 1; y < H - 1; y++) for (let x = 1; x < W - 1; x++) {
      const i = y * W + x;
      v[i] = u[i] + r * (u[i - 1] + u[i + 1] + u[i - W] + u[i + W] - 4 * u[i]);
    }
    [u, v] = [v, u];
  }
  function draw() {
    for (let i = 0; i < W * H; i++) {
      const t = Math.pow(Math.min(1, u[i]), 0.55);
      img.data[i * 4] = 43 * t * t;
      img.data[i * 4 + 1] = 255 * t;
      img.data[i * 4 + 2] = 136 * t;
      img.data[i * 4 + 3] = 255;
    }
    ctx.putImageData(img, 0, 0);
  }
  function loop() {
    if (!running) return;
    for (let k = 0; k < 4; k++) step();
    if (++frame % 90 === 0) addSource();
    draw();
    requestAnimationFrame(loop);
  }
  addSource(); addSource();
  return {
    start() { if (running) return; if (reduce) { for (let k = 0; k < 200; k++) step(); draw(); return; } running = true; loop(); },
    stop() { running = false; }
  };
})();

document.querySelectorAll('details').forEach(d => {
  d.addEventListener('toggle', () => {
    if (d.querySelector('#heat')) {
      if (d.open) { renderEq(); heat.start(); } else { heat.stop(); }
    }
  });
});
