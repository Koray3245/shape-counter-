# Geometric Shape Counter — EE409 Project 7

Live app: https://koray3245.github.io/shape-counter-/

Detects, counts and measures geometric shapes (triangle, square, rectangle, pentagon,
hexagon, heptagon, octagon, circle) in an image and reports area, perimeter and centroid
of every shape.

* `shape-detector.js` — the algorithm: a line-by-line JavaScript port of the MATLAB
  `detectShapes.m` (grayscale + Gaussian, Otsu / adaptive threshold, line removal,
  morphology, hole filling, boundary tracing, moments, RDP corner detection,
  rule-based classification). No external libraries; it gives the same results as MATLAB.
* `index.html` — user interface (same controls as the MATLAB GUI).
* `manifest.webmanifest`, `sw.js`, `icons/` — make the site installable as an app
  (Android / iPhone / Windows / macOS) and usable offline.
* `samples/` — test images.

Everything runs in the browser; images are never uploaded.
