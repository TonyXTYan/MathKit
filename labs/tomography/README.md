# Tomography

[How to use the lab](../../docs/tomography.md) explains the five signed discs, angle convention and controls.

- [scan.js](scan.js) computes the data and the successive images. [draw.js](draw.js) draws them on the page
  and in the card recorder on the separate media branch.
- [lab.js](lab.js) connects the controls, pointer input and share link. The selected ray and the number of
  views already added are independent. A link reopens a paused scan.
- [The tests](../../tests/labs/tomography.test.mjs) run in Node as part of `npm test`. For an interactive
  check, build the site with `node tools/site.mjs OUT` and serve `OUT` over HTTP.

On a phone, tap the sinogram and scrub the detector. With the keyboard, step the scan, operate both sliders
and copy the link. Check that the reopened page has the same readings and reconstruction. A hidden page
pauses the scan. With reduced motion, Step comes first and movement still requires an explicit request.
