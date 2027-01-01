# Tomography

Open the [tomography lab](../labs/tomography/). You know the object on the left. Suppose you could see only
the shadows it casts from different directions. Which details would survive in the picture on the right?

## Follow a single ray

Pick a point in the **sinogram** below the object. Its horizontal position selects the angle, its vertical
position a detector. You can also use the arrow keys on the two sliders under **Follow a ray**.

The mint line on the object shows the path of this ray. In an orange disc the reading increases with the length
of the path inside it. In a blue disc it decreases. These are signed densities in a mathematical example.
A zero reading can mean an empty path, or it can mean two contributions cancel.

Move the detector across the object at a fixed angle. The dot traces a **projection**, the graph below the
reconstruction. Turn that graph upright and colour each value by sign and magnitude. You now have one column
of the sinogram. The curved bands come from the discs moving across the detector as the angle changes.

## Build the image

The lab starts with a single projection. Choose **Add a view** to advance the scan. Each detector value contributes along a whole line.
The first few lines leave long streaks. With **Continue scan** you can watch them gradually resolve into discs.
Pause anywhere and copy a link from the bar to keep that stage of the scan.

Try these changes separately. Use **Reset** between them.

- **Try 12 views** keeps the full half turn. Do the spokes shrink as you increase the number of projections?
- **Try 90°** leaves out half the directions. Double the number of views without changing the range.
  Some edges remain blurred because more samples of the same quarter turn still miss those directions.
- **Hann** gives less weight to high frequencies than **Ramp**. Compare the rims of the discs and the
  ripples immediately outside them.

## Solve the missing-view puzzle

Open the **Missing-view puzzle**. Compare two distinct pairs of equal disks, one horizontal and one vertical. At 45° and 135° their chord sums coincide, up to floating-point arithmetic, on all 128 detector centres. The two profiles overlap: seeing one does not identify the object. Select **Measure 90°**; the vertical pair now projects to two separated positions while the horizontal pair coincides, making the difference visible. This separate three-direction experiment uses the same reviewed exact chord implementation (the midpoint of a three-view half turn supplies the extra 90° direction). It is not a reconstruction from arbitrary angles or a proof that exactly three views suffice for general tomography.

## Read the scales

The sinogram and projection use one fixed signed integral scale for the current phantom, equal to the sum of the maximum absolute chord contributions. It does not rescale when angles or coverage change. The image's nominal ±1 density scale is also fixed; pale blue/orange flags values below/above that scale. The measured range, overflow counts and a selectable pixel's signed value make ringing and overshoot visible rather than hiding them with saturation.

The detector interval is [-1,1], and 128 centre samples give Δt=1/64 and detector Nyquist frequency 32 cycles per unit. Angular spacing is A/M (midpoint views). A greater number of samples does not necessarily resolve the missing directions or eliminate angular aliasing. The **Edit the signed discs** controls change each centre, radius and signed density, within the model’s bounded detector field. Overlapping discs add, not obscure each other. Every edited projection is recomputed and the current number of acquired views is preserved. The fixed 96×96 grid is not a universal resolution claim. Export data downloads the full synthetic sinogram and the current partial image as JSON, with the coordinate convention and exact selected state (including the edited discs).

This is a first instructional slice of issue #94, not a general inverse solver. Noise, regularized reconstruction, independent Fourier-slice visualization/verification, GPU implementations and general error bounds remain outside this lab. See the complete technical validation and runtime limitations in the linked backend documents.

## What a view measures

The direction shown is the angle of the **normal** to the ray. For a unit normal $n=(\cos\theta,\sin\theta)$,
a detector at position $t$ measures along the line $x\cdot n=t$. The distance from a disc's centre $c$ to
this line is $d=|t-c\cdot n|$. A disc of radius $r$ and density $a$ contributes its density times its chord length,

```math
2a\sqrt{\max(0,r^2-d^2)}.
```

All lengths use the detector half-range as the unit. Each view has 128 detectors with centres halfway
between the bin edges. A half turn is sufficient because turning the normal through a further half turn
just reverses the detector order.

The [experiment](../labs/tomography/scan.js) uses a 96 by 96 grid on $[-0.68,0.68]^2$. It filters each projection
before spreading the readings back over the grid. During a scan it adds only the newly revealed views.
Their angles and weights stay fixed, so selecting a ray elsewhere in the sinogram leaves the accumulated
image alone. The dim columns preview the computed but not yet added views. Editing a disc changes its exact chord contributions and reconstructs using the retained count. The source picture rasterises additive signed density on the same 96×96 grid as the reconstruction, with a dashed outline for the selected disc.

The [lab checks](../tests/labs/tomography.test.mjs) intersect rays with circles independently and compare
each tested partial image with a complete calculation in which the remaining rows are zero. See
[filtered backprojection](euclidean-fbp.md) for the sampling, filter, error checks and limits of this model.
