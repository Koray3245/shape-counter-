/*
 * EE409 Project 7 - Geometric Shape Counter
 * shape-detector.js : pure JavaScript port of detectShapes.m / shapeDefaults.m
 * (same pipeline A-F, same parameters, no external library -> works offline)
 *
 * Usage:  const res = ShapeDetector.detect({width, height, data}, params);
 *         data = RGBA (Uint8ClampedArray, e.g. from canvas getImageData) or RGB.
 * Coordinates in the results are 1-based (as in MATLAB): pixel (1,1) = top-left.
 */
(function (root) {
  'use strict';

  // ---------------------------------------------------------------- defaults
  const DEFAULTS = {
    sigma: 0.5,              // Gaussian sigma (px)
    autoThreshold: true,     // Otsu threshold (false -> use p.threshold)
    threshold: 0.5,
    polarity: 'auto',        // 'auto' | 'dark' | 'light'
    thresholdMode: 'adaptive', // 'adaptive' | 'global'
    adaptiveK: 0,            // 0 = AUTO (best of autoKList); or a fixed k (shape if darker than local mean by > k)
    autoKList: [0.15, 0.10, 0.07, 0.04], // k values tried in AUTO mode
    openRadius: 1,           // opening radius (x rS)
    closeRadius: 2,          // closing radius (x rS)
    fillHoles: true,
    removeLines: true,       // remove long grid / frame lines
    lineFrac: 0.4,           // min. line length = 40 % of the image side
    clearBorder: true,       // remove objects touching the image border
    borderMargin: 0.015,     // border band = 1.5 % of the image size
    removeFrame: true,       // also remove objects touching a dark frame (screen bezel, table)
    frameDark: 0.25,         // frame = darker than 25 % of the background gray level
    maxHoleFrac: 0.3,        // holes larger than 30 % of the image are not filled (page outline)
    minArea: 100,            // min. object area in px (x rS^2)
    circThresh: 0.82,        // rule 1: circularity
    radialTol: 0.018,        // rule 1: sigma_r / mu_r
    alpha: 0.02,             // RDP eps = alpha * P
    minEdgeFrac: 0.06,       // edges shorter than 6 % of P are merged
    arTol: 0.15,             // square if aspect ratio in 1 +/- arTol
    angleTol: 10,            // right angle tolerance (deg)
    parallelTol: 10,         // parallel edge tolerance (deg)
    bulgeTol: 0.045,         // rule 2: edge bulge
    solidityTol: 0.90,       // rule 3: concave if solidity below this ...
    polySolidityTol: 0.95,   // ... and the corner polygon itself is concave (below this)
    ellipseTol: 0.05,        // rule 2: fits an ellipse if ellDev below this
    ellipseStrictTol: 0.015, // rule 2: near-perfect ellipse
    circleAxisRatio: 0.85    // ellipse with minor/major >= this -> circle
  };

  function withDefaults(p) {
    const q = Object.assign({}, DEFAULTS);
    if (p) for (const k in p) if (p[k] !== undefined && p[k] !== null && p[k] !== '') q[k] = p[k];
    return q;
  }

  // ------------------------------------------------------------ small helpers
  const mround = x => (x < 0 ? -Math.round(-x) : Math.round(x)); // MATLAB round (half away from zero)

  function gaussKernel(sigma) {
    const r = Math.ceil(2 * sigma), k = new Float64Array(2 * r + 1);
    let s = 0;
    for (let i = -r; i <= r; i++) { k[i + r] = Math.exp(-(i * i) / (2 * sigma * sigma)); s += k[i + r]; }
    for (let i = 0; i < k.length; i++) k[i] /= s;
    return k;
  }

  // separable correlation with 'replicate' border; kx along x, ky along y
  function sepFilter(src, W, H, kx, ky) {
    const tmp = new Float64Array(W * H), out = new Float64Array(W * H);
    const rx = (kx.length - 1) >> 1, ry = (ky.length - 1) >> 1;
    for (let y = 0; y < H; y++) {
      const o = y * W;
      for (let x = 0; x < W; x++) {
        let s = 0;
        for (let i = -rx; i <= rx; i++) {
          let xx = x + i; if (xx < 0) xx = 0; else if (xx >= W) xx = W - 1;
          s += kx[i + rx] * src[o + xx];
        }
        tmp[o + x] = s;
      }
    }
    for (let y = 0; y < H; y++) {
      for (let x = 0; x < W; x++) {
        let s = 0;
        for (let i = -ry; i <= ry; i++) {
          let yy = y + i; if (yy < 0) yy = 0; else if (yy >= H) yy = H - 1;
          s += ky[i + ry] * tmp[yy * W + x];
        }
        out[y * W + x] = s;
      }
    }
    return out;
  }

  // box mean filter (window w, odd) with 'replicate' border, via running sums
  function boxFilter(src, W, H, w) {
    const r = (w - 1) >> 1, tmp = new Float64Array(W * H), out = new Float64Array(W * H);
    const clampX = x => (x < 0 ? 0 : x >= W ? W - 1 : x), clampY = y => (y < 0 ? 0 : y >= H ? H - 1 : y);
    for (let y = 0; y < H; y++) {
      const o = y * W; let s = 0;
      for (let i = -r; i <= r; i++) s += src[o + clampX(i)];
      for (let x = 0; x < W; x++) {
        tmp[o + x] = s / w;
        s += src[o + clampX(x + r + 1)] - src[o + clampX(x - r)];
      }
    }
    for (let x = 0; x < W; x++) {
      let s = 0;
      for (let i = -r; i <= r; i++) s += tmp[clampY(i) * W + x];
      for (let y = 0; y < H; y++) {
        out[y * W + x] = s / w;
        s += tmp[clampY(y + r + 1) * W + x] - tmp[clampY(y - r) * W + x];
      }
    }
    return out;
  }

  // ----------------------------------------------------------- morphology
  // disk structuring element (x^2 + y^2 <= r^2): half-width of every row
  function diskRows(r) { const h = []; for (let dy = -r; dy <= r; dy++) h.push(Math.floor(Math.sqrt(r * r - dy * dy))); return h; }

  // binary dilation (outside = 0) or erosion (outside = 1) with the disk x^2 + y^2 <= r^2.
  // Erosion = complement of the dilation of the complement. The dilation stamps every horizontal run
  // of foreground, widened by the disk's half-width, into the rows above/below (difference arrays).
  function morphDisk(B, W, H, r, erode) {
    if (r <= 0) return B.slice();
    const rows = []; for (let dy = -r; dy <= r; dy++) rows.push(Math.floor(Math.sqrt(r * r - dy * dy)));
    const W1 = W + 1, diff = new Int32Array(W1 * H), out = new Uint8Array(W * H);
    for (let y = 0; y < H; y++) {
      const o = y * W;
      let x = 0;
      while (x < W) {
        const on = erode ? !B[o + x] : B[o + x];
        if (!on) { x++; continue; }
        let e = x;
        while (e + 1 < W && (erode ? !B[o + e + 1] : B[o + e + 1])) e++;
        for (let k = 0; k <= 2 * r; k++) {
          const yy = y + k - r; if (yy < 0 || yy >= H) continue;
          const hw = rows[k], a = x - hw < 0 ? 0 : x - hw, b = e + hw + 1 > W ? W : e + hw + 1;
          diff[yy * W1 + a]++; diff[yy * W1 + b]--;
        }
        x = e + 1;
      }
    }
    for (let y = 0; y < H; y++) {
      let c = 0; const o = y * W, d = y * W1;
      for (let x = 0; x < W; x++) { c += diff[d + x]; out[o + x] = erode ? (c > 0 ? 0 : 1) : (c > 0 ? 1 : 0); }
    }
    return out;
  }
  const imclose = (B, W, H, r) => morphDisk(morphDisk(B, W, H, r, false), W, H, r, true);
  const imopen = (B, W, H, r) => morphDisk(morphDisk(B, W, H, r, true), W, H, r, false);

  // opening with a horizontal / vertical line of length L: keeps runs that contain the line
  function lineOpen(B, W, H, L, vertical) {
    const half = Math.floor(L / 2), n = 2 * half + 1;  // line SE has 2*floor(L/2)+1 pixels
    const out = new Uint8Array(W * H);
    const len = vertical ? H : W, cnt = vertical ? W : H;
    for (let c = 0; c < cnt; c++) {
      const idx = i => (vertical ? i * W + c : c * W + i);
      let i = 0;
      while (i < len) {
        if (!B[idx(i)]) { i++; continue; }
        let j = i; while (j < len && B[idx(j)]) j++;
        const run = j - i, a = i === 0, b = j === len;
        let need = n;                                   // interior run: must hold the whole line
        if (a && b) need = 0; else if (a || b) need = half + 1; // border: outside counts as foreground for erosion
        if (run >= need) for (let k = i; k < j; k++) out[idx(k)] = 1;
        i = j;
      }
    }
    return out;
  }

  // ---------------------------------------------------------- labelling
  // 8- or 4-connected labelling; labels numbered in MATLAB (column-major) order
  function bwlabel(B, W, H, conn) {
    const L = new Int32Array(W * H), stack = new Int32Array(W * H);
    const DX = conn === 4 ? [0, -1, 1, 0] : [-1, 0, 1, -1, 1, -1, 0, 1];
    const DY = conn === 4 ? [-1, 0, 0, 1] : [-1, -1, -1, 0, 0, 1, 1, 1];
    const nn = DX.length;
    let n = 0;
    for (let x = 0; x < W; x++) for (let y = 0; y < H; y++) {   // column-major scan (MATLAB order)
      const s0 = y * W + x;
      if (!B[s0] || L[s0]) continue;
      n++; let sp = 0; stack[sp++] = s0; L[s0] = n;
      while (sp) {
        const q = stack[--sp], qy = (q / W) | 0, qx = q - qy * W;
        for (let j = 0; j < nn; j++) {
          const xx = qx + DX[j], yy = qy + DY[j];
          if (xx < 0 || yy < 0 || xx >= W || yy >= H) continue;
          const t = yy * W + xx;
          if (B[t] && !L[t]) { L[t] = n; stack[sp++] = t; }
        }
      }
    }
    return { L, n };
  }

  function imfillHoles(B, W, H, maxFrac) {    // background not reachable from the border (4-conn) -> 1
    const out = B.slice(), seen = new Uint8Array(W * H), stack = new Int32Array(W * H);
    let sp = 0;
    const push = i => { if (!B[i] && !seen[i]) { seen[i] = 1; stack[sp++] = i; } };
    for (let x = 0; x < W; x++) { push(x); push((H - 1) * W + x); }
    for (let y = 0; y < H; y++) { push(y * W); push(y * W + W - 1); }
    while (sp) {
      const q = stack[--sp], qx = q % W, qy = (q - qx) / W;
      if (qx > 0) push(q - 1); if (qx < W - 1) push(q + 1);
      if (qy > 0) push(q - W); if (qy < H - 1) push(q + W);
    }
    // holes = background parts not reached from the border; very large holes (page outline) stay empty
    const hol = new Uint8Array(W * H);
    for (let i = 0; i < W * H; i++) if (!B[i] && !seen[i]) hol[i] = 1;
    const g = bwlabel(hol, W, H, 4), cnt = new Int32Array(g.n + 1);
    for (let i = 0; i < W * H; i++) cnt[g.L[i]]++;
    for (let i = 0; i < W * H; i++) if (hol[i] && cnt[g.L[i]] <= maxFrac * W * H) out[i] = 1;
    return out;
  }

  function bwareaopen(B, W, H, P) {           // delete 8-connected objects with fewer than P pixels
    const { L, n } = bwlabel(B, W, H, 8), cnt = new Int32Array(n + 1);
    for (let i = 0; i < W * H; i++) cnt[L[i]]++;
    const out = new Uint8Array(W * H);
    for (let i = 0; i < W * H; i++) if (L[i] && cnt[L[i]] >= P) out[i] = 1;
    return out;
  }

  // Moore-neighbour boundary tracing (8-conn) of object `lab`, start = first pixel in column-major order
  function traceBoundary(L, W, H, lab, sx, sy) {
    // directions clockwise (image coordinates, y down), starting at West
    const DX = [-1, -1, 0, 1, 1, 1, 0, -1], DY = [0, -1, -1, -1, 0, 1, 1, 1];
    const inside = (x, y) => x >= 0 && y >= 0 && x < W && y < H && L[y * W + x] === lab;
    const pts = [[sx, sy]];
    // find first neighbour clockwise starting from West (west is background)
    let x = sx, y = sy, dir = 0, found = false;
    for (let k = 0; k < 8; k++) { const d = k; if (inside(x + DX[d], y + DY[d])) { dir = d; found = true; break; } }
    if (!found) return [[sx, sy], [sx, sy]];
    const sx2 = x + DX[dir], sy2 = y + DY[dir];
    x = sx2; y = sy2; pts.push([x, y]);
    let back = (dir + 4) % 8;                          // direction pointing back to the previous pixel
    const maxIter = 4 * W * H + 10;
    for (let it = 0; it < maxIter; it++) {
      let nd = -1;
      for (let k = 1; k <= 8; k++) { const d = (back + k) % 8; if (inside(x + DX[d], y + DY[d])) { nd = d; break; } }
      const nx = x + DX[nd], ny = y + DY[nd];
      if (x === sx && y === sy && nx === sx2 && ny === sy2) break;  // Jacob's stopping criterion
      x = nx; y = ny; pts.push([x, y]);
      back = (nd + 4) % 8;
    }
    // last point equals the start point (closed list, like MATLAB)
    return pts;
  }

  // ---------------------------------------------------------- statistics
  const mean = a => { let s = 0; for (const v of a) s += v; return s / a.length; };
  const std = a => { const m = mean(a); let s = 0; for (const v of a) s += (v - m) * (v - m); return Math.sqrt(s / Math.max(a.length - 1, 1)); };
  const median = a => { const b = Array.from(a).sort((p, q) => p - q), n = b.length; return n % 2 ? b[(n - 1) / 2] : (b[n / 2 - 1] + b[n / 2]) / 2; };
  const EPS = 2.220446049250313e-16;

  // ---------------------------------------------------------- step A/B helpers
  function otsuThreshold(G) {
    const h = new Float64Array(256), N = G.length;
    for (let i = 0; i < N; i++) h[mround(G[i] * 255)]++;
    for (let i = 0; i < 256; i++) h[i] /= N;
    let best = Infinity, T = 0.5;
    for (let t = 0; t <= 254; t++) {
      let w0 = 0; for (let i = 0; i <= t; i++) w0 += h[i];
      const w1 = 1 - w0;
      if (w0 === 0 || w1 === 0) continue;
      let m0 = 0, m1 = 0;
      for (let i = 0; i <= t; i++) m0 += i * h[i]; m0 /= w0;
      for (let i = t + 1; i < 256; i++) m1 += i * h[i]; m1 /= w1;
      let v0 = 0, v1 = 0;
      for (let i = 0; i <= t; i++) v0 += (i - m0) * (i - m0) * h[i]; v0 /= w0;
      for (let i = t + 1; i < 256; i++) v1 += (i - m1) * (i - m1) * h[i]; v1 /= w1;
      const sw = w0 * v0 + w1 * v1;
      if (sw < best) { best = sw; T = (t + 0.5) / 255; }
    }
    return T;
  }

  function backgroundGray(R, Gc, Bc, W, H) {   // gray level of the most frequent (8x8x8 quantised) colour
    const h = new Int32Array(512);               // only the central 60 % x 60 % (a dark frame is not the background)
    const q = v => Math.min(Math.floor(v * 8), 7);
    const x0 = Math.floor(0.2 * W), x1 = Math.ceil(0.8 * W), y0 = Math.floor(0.2 * H), y1 = Math.ceil(0.8 * H);
    for (let y = y0; y < y1; y++) for (let x = x0; x < x1; x++) { const i = y * W + x; h[q(R[i]) * 64 + q(Gc[i]) * 8 + q(Bc[i])]++; }
    let m = 0; for (let i = 1; i < 512; i++) if (h[i] > h[m]) m = i;
    const c = [(Math.floor(m / 64) + 0.5) / 8, ((Math.floor(m / 8) % 8) + 0.5) / 8, ((m % 8) + 0.5) / 8];
    return 0.299 * c[0] + 0.587 * c[1] + 0.114 * c[2];
  }

  // ---------------------------------------------------------- step E helpers
  function rdpOpen(P, epsv) {
    const n = P.length, keep = new Uint8Array(n);
    keep[0] = 1; keep[n - 1] = 1;
    const stack = [[0, n - 1]];
    while (stack.length) {
      const [s, e] = stack.pop();
      if (e <= s + 1) continue;
      const a = P[s], dx = P[e][0] - a[0], dy = P[e][1] - a[1], nd = Math.hypot(dx, dy);
      let dmax = -1, j = -1;
      for (let i = s + 1; i < e; i++) {
        const d = nd < EPS ? Math.hypot(P[i][0] - a[0], P[i][1] - a[1])
                           : Math.abs(dx * (P[i][1] - a[1]) - dy * (P[i][0] - a[0])) / nd;
        if (d > dmax) { dmax = d; j = i; }
      }
      if (dmax > epsv) { keep[j] = 1; stack.push([s, j], [j, e]); }
    }
    return keep;
  }

  function rdpClosed(Pts, c, epsv) {
    const n = Pts.length;
    let i1 = 0, best = -1;
    for (let i = 0; i < n; i++) { const d = (Pts[i][0] - c[0]) ** 2 + (Pts[i][1] - c[1]) ** 2; if (d > best) { best = d; i1 = i; } }
    const P = Pts.slice(i1).concat(Pts.slice(0, i1));            // anchor 1 first
    let i2 = 0; best = -1;
    for (let i = 0; i < n; i++) { const d = (P[i][0] - P[0][0]) ** 2 + (P[i][1] - P[0][1]) ** 2; if (d > best) { best = d; i2 = i; } }
    const k1 = rdpOpen(P.slice(0, i2 + 1), epsv);
    const k2 = rdpOpen(P.slice(i2).concat([P[0]]), epsv);
    const keep = new Uint8Array(n);
    for (let i = 0; i <= i2; i++) keep[i] = k1[i];
    for (let i = i2; i < n; i++) keep[i] = keep[i] | k2[i - i2];
    let V = []; for (let i = 0; i < n; i++) if (keep[i]) V.push(P[i].slice());

    while (V.length > 3) {                                        // remove false corners, weakest first
      const m = V.length; let dmin = Infinity, j = -1;
      for (let i = 0; i < m; i++) {
        const pv = V[(i - 1 + m) % m], nx = V[(i + 1) % m];
        const dx = nx[0] - pv[0], dy = nx[1] - pv[1], nd = Math.max(Math.hypot(dx, dy), EPS);
        const d = Math.abs(dx * (V[i][1] - pv[1]) - dy * (V[i][0] - pv[0])) / nd;
        if (d < dmin) { dmin = d; j = i; }
      }
      if (dmin >= epsv) break;
      V.splice(j, 1);
    }
    return V;
  }

  function lineIntersect(a1, a2, b1, b2) {
    const d1 = [a2[0] - a1[0], a2[1] - a1[1]], d2 = [b2[0] - b1[0], b2[1] - b1[1]];
    const den = d1[0] * d2[1] - d1[1] * d2[0];
    if (Math.abs(den) < 1e-9 * Math.max(Math.hypot(...d1) * Math.hypot(...d2), EPS)) return null;
    const t = ((b1[0] - a1[0]) * d2[1] - (b1[1] - a1[1]) * d2[0]) / den;
    const X = [a1[0] + t * d1[0], a1[1] + t * d1[1]];
    const mid = [(a2[0] + b1[0]) / 2, (a2[1] + b1[1]) / 2];
    if (Math.hypot(X[0] - mid[0], X[1] - mid[1]) > 2 * Math.hypot(b1[0] - a2[0], b1[1] - a2[1]) + 5) return null;
    return X;
  }

  function mergeShortEdges(V, minLen) {
    V = V.map(v => v.slice());
    while (V.length > 3) {
      const n = V.length; let lmin = Infinity, i = -1;
      for (let k = 0; k < n; k++) { const L = Math.hypot(V[(k + 1) % n][0] - V[k][0], V[(k + 1) % n][1] - V[k][1]); if (L < lmin) { lmin = L; i = k; } }
      if (lmin >= minLen) break;
      const j = (i + 1) % n, ip = (i - 1 + n) % n, jn = (j + 1) % n;
      let X = lineIntersect(V[ip], V[i], V[j], V[jn]);
      if (!X) X = [(V[i][0] + V[j][0]) / 2, (V[i][1] + V[j][1]) / 2];
      V[i] = X; V.splice(j, 1);
    }
    return V;
  }

  function edgeBulge(Pts, V, c) {
    const n = V.length, m = Pts.length;
    const D = new Float64Array(m).fill(Infinity), E = new Int32Array(m).fill(-1), T = new Float64Array(m), S = new Float64Array(m);
    for (let i = 0; i < n; i++) {
      const a = V[i], b = V[(i + 1) % n], d = [b[0] - a[0], b[1] - a[1]];
      const dd = Math.max(d[0] * d[0] + d[1] * d[1], EPS), nl = Math.max(Math.hypot(d[0], d[1]), EPS);
      let nr = [d[1] / nl, -d[0] / nl];
      if (nr[0] * (a[0] - c[0]) + nr[1] * (a[1] - c[1]) < 0) nr = [-nr[0], -nr[1]];
      for (let k = 0; k < m; k++) {
        const px = Pts[k][0] - a[0], py = Pts[k][1] - a[1];
        const t = (px * d[0] + py * d[1]) / dd, tc = Math.min(Math.max(t, 0), 1);
        const di = Math.hypot(px - tc * d[0], py - tc * d[1]);
        if (di < D[k]) { D[k] = di; E[k] = i; T[k] = t; S[k] = px * nr[0] + py * nr[1]; }
      }
    }
    const r = new Float64Array(n);
    for (let i = 0; i < n; i++) {
      let s = 0, cnt = 0;
      for (let k = 0; k < m; k++) if (E[k] === i && T[k] > 0.2 && T[k] < 0.8) { s += S[k]; cnt++; }
      if (cnt >= 3) {
        const b = V[(i + 1) % n];
        r[i] = (s / cnt) / Math.max(Math.hypot(b[0] - V[i][0], b[1] - V[i][1]), EPS);
      }
    }
    return median(r);
  }

  function ellipseFit(xs, ys, xc, yc, bx, by) {
    const N = xs.length; let sxx = 0, sxy = 0, syy = 0;
    for (let i = 0; i < N; i++) { const dx = xs[i] - xc, dy = ys[i] - yc; sxx += dx * dx; sxy += dx * dy; syy += dy * dy; }
    sxx /= N; sxy /= N; syy /= N;
    const det = sxx * syy - sxy * sxy;
    const i11 = syy / det, i12 = -sxy / det, i22 = sxx / det;  // inverse covariance
    const q = new Float64Array(bx.length);
    for (let k = 0; k < bx.length; k++) {
      const dx = bx[k] - xc, dy = by[k] - yc;
      q[k] = Math.sqrt(Math.max(dx * dx * i11 + 2 * dx * dy * i12 + dy * dy * i22, 0)) / 2;
    }
    const ellDev = std(q) / mean(q);
    const tr = sxx + syy, cm = Math.sqrt(Math.max(((sxx - syy) / 2) ** 2 + sxy * sxy, 0));
    const l1 = tr / 2 + cm, l2 = tr / 2 - cm;
    return { ellDev, axisRatio: Math.sqrt(Math.max(l2, 0) / l1) };
  }

  function convexHullArea(bx, by) {
    const pts = bx.map((x, i) => [x, by[i]]).sort((a, b) => a[0] - b[0] || a[1] - b[1]);
    const cross = (o, a, b) => (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
    const lo = [], up = [];
    for (const p of pts) { while (lo.length >= 2 && cross(lo[lo.length - 2], lo[lo.length - 1], p) <= 0) lo.pop(); lo.push(p); }
    for (let i = pts.length - 1; i >= 0; i--) { const p = pts[i]; while (up.length >= 2 && cross(up[up.length - 2], up[up.length - 1], p) <= 0) up.pop(); up.push(p); }
    const h = lo.slice(0, -1).concat(up.slice(0, -1));
    let a = 0, P = 0;
    for (let i = 0; i < h.length; i++) {
      const p = h[i], q = h[(i + 1) % h.length];
      a += p[0] * q[1] - q[0] * p[1]; P += Math.hypot(q[0] - p[0], q[1] - p[1]);
    }
    return Math.abs(a) / 2 + 0.5 * P + Math.PI / 4;
  }

  function polySolidity(V) {                   // area of the corner polygon / area of its convex hull
    if (V.length < 4) return 1;
    const area = P => { let a = 0; for (let i = 0; i < P.length; i++) { const j = (i + 1) % P.length; a += P[i][0] * P[j][1] - P[j][0] * P[i][1]; } return Math.abs(a) / 2; };
    const pts = V.map(v => v.slice()).sort((p, q) => p[0] - q[0] || p[1] - q[1]);
    const cr = (o, a, b) => (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
    const lo = [], up = [];
    for (const q of pts) { while (lo.length >= 2 && cr(lo[lo.length - 2], lo[lo.length - 1], q) <= 0) lo.pop(); lo.push(q); }
    for (let i = pts.length - 1; i >= 0; i--) { const q = pts[i]; while (up.length >= 2 && cr(up[up.length - 2], up[up.length - 1], q) <= 0) up.pop(); up.push(q); }
    return area(V) / Math.max(area(lo.slice(0, -1).concat(up.slice(0, -1))), 1e-9);
  }

  function interiorAngles(V) {
    const n = V.length, out = [];
    for (let i = 0; i < n; i++) {
      const pv = V[(i - 1 + n) % n], nx = V[(i + 1) % n];
      const u = [pv[0] - V[i][0], pv[1] - V[i][1]], v = [nx[0] - V[i][0], nx[1] - V[i][1]];
      const c = (u[0] * v[0] + u[1] * v[1]) / Math.max(Math.hypot(...u) * Math.hypot(...v), EPS);
      out.push(Math.acos(Math.min(Math.max(c, -1), 1)) * 180 / Math.PI);
    }
    return out;
  }

  function lineAngle(u, v) {
    const c = Math.abs(u[0] * v[0] + u[1] * v[1]) / Math.max(Math.hypot(...u) * Math.hypot(...v), EPS);
    return Math.acos(Math.min(c, 1)) * 180 / Math.PI;
  }

  function momentAspectRatio(xs, ys, xc, yc) {
    let m20 = 0, m02 = 0, m11 = 0; const N = xs.length;
    for (let i = 0; i < N; i++) { const dx = xs[i] - xc, dy = ys[i] - yc; m20 += dx * dx; m02 += dy * dy; m11 += dx * dy; }
    m20 /= N; m02 /= N; m11 /= N;
    const common = Math.sqrt(((m20 - m02) / 2) ** 2 + m11 * m11);
    const l1 = (m20 + m02) / 2 + common, l2 = (m20 + m02) / 2 - common;
    return Math.sqrt(l1 / Math.max(l2, EPS));
  }

  function classifyQuad(V, xs, ys, xc, yc, p) {
    let AR = NaN, subtype = '', type;
    const ang = interiorAngles(V);
    const E = V.map((v, i) => [V[(i + 1) % 4][0] - v[0], V[(i + 1) % 4][1] - v[1]]);
    const L = E.map(e => Math.hypot(e[0], e[1]));
    const par13 = lineAngle(E[0], E[2]) <= p.parallelTol;
    const par24 = lineAngle(E[1], E[3]) <= p.parallelTol;
    const equalSides = Math.min(...L) / Math.max(...L) >= 1 - p.arTol;
    if (ang.every(a => Math.abs(a - 90) <= p.angleTol)) {
      AR = momentAspectRatio(xs, ys, xc, yc);
      type = (AR >= 1 - p.arTol && AR <= 1 + p.arTol) ? 'Square' : 'Rectangle';
    } else if (par13 && par24) {
      type = 'Quadrilateral'; subtype = equalSides ? 'Rhombus' : 'Parallelogram';
    } else if (par13 || par24) {
      type = 'Quadrilateral'; subtype = 'Trapezoid';
    } else {
      type = 'Quadrilateral';
      const tol = 1 - p.arTol, eq = (a, b) => Math.min(a, b) / Math.max(a, b) >= tol;
      if ((eq(L[0], L[1]) && eq(L[2], L[3])) || (eq(L[1], L[2]) && eq(L[3], L[0]))) subtype = 'Kite';
    }
    return { type, subtype, AR };
  }

  // ================================================================= detect
  function detect(img, params) {
    const p = withDefaults(params);
    const W = img.width, H = img.height, N = W * H, src = img.data;
    if (!W || !H) throw new Error('Input image is empty.');
    const ch = src.length / N;                         // 4 = RGBA, 3 = RGB, 1 = gray

    // ---- A) grayscale + Gaussian
    const R = new Float64Array(N), Gc = new Float64Array(N), Bc = new Float64Array(N);
    for (let i = 0; i < N; i++) {
      if (ch >= 3) { R[i] = src[i * ch] / 255; Gc[i] = src[i * ch + 1] / 255; Bc[i] = src[i * ch + 2] / 255; }
      else { R[i] = Gc[i] = Bc[i] = src[i * ch] / 255; }
    }
    let G = new Float64Array(N);
    for (let i = 0; i < N; i++) G[i] = 0.299 * R[i] + 0.587 * Gc[i] + 0.114 * Bc[i];
    let Rs = R, Gs = Gc, Bs = Bc;
    if (p.sigma > 0) {
      const k = gaussKernel(p.sigma);
      G = sepFilter(G, W, H, k, k);
      Rs = sepFilter(R, W, H, k, k); Gs = sepFilter(Gc, W, H, k, k); Bs = sepFilter(Bc, W, H, k, k);
    }

    // ---- B) threshold -> binary mask
    const T = p.autoThreshold ? otsuThreshold(G) : p.threshold;
    let B = new Uint8Array(N);
    for (let i = 0; i < N; i++) B[i] = G[i] > T ? 1 : 0;
    const bgGray = backgroundGray(Rs, Gs, Bs, W, H);
    let invert;
    if (p.polarity === 'dark') invert = true; else if (p.polarity === 'light') invert = false; else invert = bgGray > T;
    if (invert) for (let i = 0; i < N; i++) B[i] = 1 - B[i];
    const F0 = new Uint8Array(N);                      // FRAME candidates: much darker (brighter) than the background
    for (let i = 0; i < N; i++) F0[i] = invert ? (G[i] < p.frameDark * bgGray ? 1 : 0)
                                               : (G[i] > bgGray + (1 - p.frameDark) * (1 - bgGray) ? 1 : 0);

    // FRAME: thick dark regions that reach the image border (screen bezel, dark table), >= 1 % of the image
    const big = Math.max(W, H), mg = Math.max(2, mround(p.borderMargin * big));
    const edge = new Uint8Array(N);
    for (let y = 0; y < H; y++) for (let x = 0; x < W; x++) if (x < mg || x >= W - mg || y < mg || y >= H - mg) edge[y * W + x] = 1;
    const Fr = new Uint8Array(N);
    if (p.removeFrame) {
      const T0 = imopen(F0, W, H, Math.max(2, mround(0.01 * big)));
      const g = bwlabel(T0, W, H, 8), cnt = new Int32Array(g.n + 1), touch = new Uint8Array(g.n + 1);
      for (let i = 0; i < N; i++) { cnt[g.L[i]]++; if (edge[i]) touch[g.L[i]] = 1; }
      for (let i = 0; i < N; i++) { const l = g.L[i]; if (l && touch[l] && cnt[l] >= 0.01 * N) Fr[i] = 1; }
    }

    let D = null, M = null, kList = [NaN];
    if (p.thresholdMode === 'adaptive') {             // ADAPTIVE threshold (photos, faint lines, uneven light)
      D = new Float64Array(N);
      for (let i = 0; i < N; i++) D[i] = invert ? Math.min(Rs[i], Gs[i], Bs[i]) : 1 - Math.max(Rs[i], Gs[i], Bs[i]);
      const w = 2 * mround(Math.max(W, H) / 16) + 1;
      // local mean WITHOUT the frame pixels (normalized box filter); otherwise a black screen bezel
      // inside the window lowers the mean and the lines close to it are lost
      const Dm = new Float64Array(N), Wm = new Float64Array(N);
      for (let i = 0; i < N; i++) { Wm[i] = Fr[i] ? 0 : 1; Dm[i] = Wm[i] * D[i]; }
      const S1 = boxFilter(Dm, W, H, w), S0 = boxFilter(Wm, W, H, w);
      M = new Float64Array(N);
      for (let i = 0; i < N; i++) M[i] = S0[i] > 1e-6 ? S1[i] / S0[i] : D[i];
      kList = p.adaptiveK > 0 ? [p.adaptiveK] : p.autoKList;   // AUTO: try several k values
    }

    const rS = Math.max(1, mround(Math.max(W, H) / 800));
    const band = new Uint8Array(N);                   // objects touching this band are removed
    if (p.clearBorder) {
      for (let i = 0; i < N; i++) if (edge[i]) band[i] = 1;          // 1.5 % image border
      if (p.removeFrame) {                                            // + the frame, grown by 0.5 %
        const Fd = morphDisk(Fr, W, H, Math.max(2, mround(0.005 * big)), false);
        for (let i = 0; i < N; i++) if (Fd[i]) band[i] = 1;
      }
    }

    let best = null;                                  // run steps B-F for every k, keep the most recognised shapes
    for (const k of kList) {
      let Bk = B;
      if (!isNaN(k)) { Bk = new Uint8Array(N); for (let i = 0; i < N; i++) Bk[i] = D[i] < M[i] * (1 - k) ? 1 : 0; }
      const r = segmentAndClassify(Bk, W, H, p, rS, band);
      r.adaptiveK = k;
      r.score = r.shapes.filter(s => s.type !== 'Other' || s.subtype.startsWith('concave')).length; // well-formed shapes
      if (!best || r.score > best.score) best = r;
    }
    return { shapes: best.shapes, mask: best.mask, gray: G, threshold: T, inverted: invert, bgGray,
             adaptiveK: best.adaptiveK, width: W, height: H, params: p };
  }

  function segmentAndClassify(B, W, H, p, rS, band) {
    const N = W * H;
    if (p.removeLines) {
      const Lh = Math.max(3, mround(p.lineFrac * W)), Lv = Math.max(3, mround(p.lineFrac * H));
      const lh = lineOpen(B, W, H, Lh, false), lv = lineOpen(B, W, H, Lv, true);
      B = B.slice();
      for (let i = 0; i < N; i++) if (lh[i] || lv[i]) B[i] = 0;
    }
    if (p.closeRadius > 0) B = imclose(B, W, H, mround(p.closeRadius * rS));
    if (p.clearBorder) {
      B = B.slice();
      const { L, n } = bwlabel(B, W, H, 8), kill = new Uint8Array(n + 1);
      for (let i = 0; i < N; i++) if (band[i] && L[i]) kill[L[i]] = 1;
      for (let i = 0; i < N; i++) if (kill[L[i]]) B[i] = 0;
    }
    if (p.fillHoles) B = imfillHoles(B, W, H, p.maxHoleFrac);
    if (p.openRadius > 0) B = imopen(B, W, H, mround(p.openRadius * rS));
    B = bwareaopen(B, W, H, Math.max(1, mround(p.minArea * rS * rS)));

    // ---- C) labelling + boundaries
    const { L, n } = bwlabel(B, W, H, 8);
    const px = Array.from({ length: n + 1 }, () => []);
    const first = new Int32Array(n + 1).fill(-1);
    for (let x = 0; x < W; x++) for (let y = 0; y < H; y++) {      // column-major: first pixel = start of the trace
      const l = L[y * W + x]; if (!l) continue;
      if (first[l] < 0) first[l] = y * W + x;
      px[l].push(x + 1, y + 1);                                       // 1-based coordinates (MATLAB)
    }

    const shapes = [];
    for (let k = 1; k <= n; k++) {
      // ---- D) area, centroid, perimeter
      const P2 = px[k], A = P2.length / 2;
      const xs = new Float64Array(A), ys = new Float64Array(A);
      let sx = 0, sy = 0;
      for (let i = 0; i < A; i++) { xs[i] = P2[2 * i]; ys[i] = P2[2 * i + 1]; sx += xs[i]; sy += ys[i]; }
      const xc = sx / A, yc = sy / A;
      const f = first[k], b = traceBoundary(L, W, H, k, f % W, Math.floor(f / W)).map(q => [q[0] + 1, q[1] + 1]);
      let P = 0;
      for (let i = 1; i < b.length; i++) P += Math.hypot(b[i][0] - b[i - 1][0], b[i][1] - b[i - 1][1]);
      if (b.length < 4 || P <= 0) continue;
      const open = b.slice(0, -1), bx = open.map(q => q[0]), by = open.map(q => q[1]);

      // ---- E) features
      const C = 4 * Math.PI * A / (P * P);
      const r = open.map(q => Math.hypot(q[0] - xc, q[1] - yc));
      const radialDev = std(r) / mean(r);
      let V = rdpClosed(open, [xc, yc], p.alpha * P);
      const Vraw = V.map(v => v.slice());
      V = mergeShortEdges(V, p.minEdgeFrac * P);
      let nV = V.length, AR = NaN;
      const bulge = edgeBulge(open, V, [xc, yc]);
      const { ellDev, axisRatio } = ellipseFit(xs, ys, xc, yc, bx, by);
      const solidity = A / Math.max(convexHullArea(b.map(q => q[0]), b.map(q => q[1])), 1);

      let type, subtype = '';
      if (C >= p.circThresh && radialDev < p.radialTol) {             // RULE 1
        type = 'Circle'; nV = 0;
      } else if (bulge > p.bulgeTol || ellDev < p.ellipseStrictTol) { // RULE 2
        if (ellDev < p.ellipseTol) {
          nV = 0;
          if (axisRatio >= p.circleAxisRatio) type = 'Circle'; else { type = 'Other'; subtype = 'Ellipse'; }
        } else { type = 'Other'; subtype = 'curved'; }
      } else if (solidity < p.solidityTol && polySolidity(Vraw) < p.polySolidityTol) { // RULE 3 (corner polygon concave too)
        type = 'Other'; V = Vraw; nV = V.length; subtype = `concave, ${nV} corners`;
      } else {                                                        // RULE 4
        switch (nV) {
          case 3: type = 'Triangle'; break;
          case 4: { const q = classifyQuad(V, xs, ys, xc, yc, p); type = q.type; subtype = q.subtype; AR = q.AR; break; }
          case 5: type = 'Pentagon'; break;
          case 6: type = 'Hexagon'; break;
          case 7: type = 'Heptagon'; break;
          case 8: type = 'Octagon'; break;
          default: type = 'Other'; subtype = `${nV} corners`;
        }
      }
      let minx = Infinity, miny = Infinity, maxx = -Infinity, maxy = -Infinity;
      for (const q of b) { minx = Math.min(minx, q[0]); maxx = Math.max(maxx, q[0]); miny = Math.min(miny, q[1]); maxy = Math.max(maxy, q[1]); }
      shapes.push({
        id: shapes.length + 1, type, subtype, label: subtype ? `${type} (${subtype})` : type,
        nVertices: nV, area: A, perimeter: P, centroid: [xc, yc],
        circularity: C, radialDev, aspectRatio: AR, bulge, solidity, ellDev, axisRatio,
        vertices: V, boundary: b, bbox: [minx, miny, maxx - minx + 1, maxy - miny + 1]
      });
    }
    return { shapes, mask: B };
  }

  const api = { detect, DEFAULTS, withDefaults };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.ShapeDetector = api;
})(typeof self !== 'undefined' ? self : this);
