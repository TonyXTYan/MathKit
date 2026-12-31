# Finite time-frequency and overlap-add (B1)

Staged backend #18/#46. Explicit stacked dependency #136 at cddf4953e9f9a70f68df28215dc168a7e42747ff, reuse actual FFT and native scalar/AVX paths; nonpower bounded fallback reuses main direct Fourier. Merge #136 first, retarget and independently revalidate. Scope: real STFT full complex frame spectra, unit-consistent one-sided density/power, inverse weighted overlap-add coverage and bounded linear/circular convolution. No duplicate transforms, no production UI or Pages; draft only.
