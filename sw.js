// Service worker: caches the app so it also works offline after the first visit.
const CACHE = 'shape-counter-v5';
const FILES = [
  './', 'index.html', 'shape-detector.js', 'manifest.webmanifest',
  'icons/icon-192.png', 'icons/icon-512.png',
  'samples/sixteen_shapes.png', 'samples/web_shapes.png', 'samples/grid_shapes.png',
  'samples/hand_drawn_1.jpg', 'samples/hand_drawn_2.jpg', 'samples/foam_blocks.jpg',
  'samples/phone_photo.jpg', 'samples/dark_background.png'
];
self.addEventListener('install', e => {
  e.waitUntil(caches.open(CACHE).then(c => c.addAll(FILES)).then(() => self.skipWaiting()));
});
self.addEventListener('activate', e => {
  e.waitUntil(caches.keys().then(ks => Promise.all(ks.filter(k => k !== CACHE).map(k => caches.delete(k))))
    .then(() => self.clients.claim()));
});
// network first (so updates on GitHub show up), cache as fallback when offline
self.addEventListener('fetch', e => {
  if (e.request.method !== 'GET') return;
  e.respondWith(
    fetch(e.request).then(r => {
      const copy = r.clone();
      caches.open(CACHE).then(c => c.put(e.request, copy));
      return r;
    }).catch(() => caches.match(e.request, { ignoreSearch: true }))
  );
});
