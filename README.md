# Pictures and films

This branch holds the pictures and films of the site and shares no history with `main`. Never merge it. `assets-only.lock` on `main` names the commit that the site takes.

`media/labs/NAME.webp` is the picture of a lab on its card, 640 by 400, and `media/labs/NAME.mp4` the clip that plays over it, 960 by 600, which starts with the same picture and loops. `media/labs/record.mjs` draws both with the lab's own code. The diffusion lab's is its two words, HOT and COLD: steps 6% beyond the limit cover them with a checkerboard, and shorter ones wipe it away again. It runs at half the speed of the page and lasts 6.7 s.

For tomography the object, reconstruction, sinogram and selected detector profile come from the lab's own calculation and drawings. Its silent 8.7-second clip starts with the completed scan, then builds it again a projection at a time. Run `node media/labs/record.mjs MATHKIT PACKAGES tomography media/labs` as described at the top of the script.

`media/intro-960.mp4` and its still `media/intro-960.webp` are temporary, until the kit has a film of its own. `media/intro.html` draws them: open it in a browser.
