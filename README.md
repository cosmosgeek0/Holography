# Holography

**Local junctions and six-mark controls.** The paper derives the four-arm examples in which changing the endpoint radii or freezing the clock changes the local length comparison. Exact divider and six-endpoint tests show where a stationary network can lose to a competing forest. [Read the PDF](local-junction-six-mark-controls.pdf) · [LaTeX](local-junction-six-mark-controls.tex).

## A tripartite holographic signal bound for moving partitions of the vacuum AdS₃ disk

For a moving spacelike boundary circle in the global AdS₃ vacuum, the paper constructs a stationary geodesic network whose renormalized length is bounded above by the combined lengths of the two selected cuts. The comparison allows disconnected boundary regions and treats tied choices of cuts individually. The boundary entropy interpretation uses the additional assumptions stated in the paper.

[Read the PDF](Vacuum%20tripartite%20signal.pdf) · [Editable LaTeX](Vacuum%20tripartite%20signal.tex)

## A strict gap between full-rim maximin and least-extremal webs in smooth AdS₃ matter

A smooth spacetime with matter separates two proposed costs for three-way partitions with a fixed boundary circle. One cost minimizes on each spatial slice and then maximizes over slices; the other minimizes over stationary spacetime networks. The paper exhibits a strict difference and explains which binary-surface comparisons still hold.

[Read the PDF](full-rim-maximin-gap.pdf) · [Editable LaTeX](full-rim-maximin-gap.tex)

## Pinned geodesics and curvature-controlled tripartite comparisons

A common acausal graph realizes several binary lengths for one fixed interior event. Additional curvature hypotheses give a three-arc comparison. Under strict null convergence alone the free-junction conclusion retains an alternative.

[Read the PDF](pinned-geodesics-curvature.pdf) · [Editable LaTeX](pinned-geodesics-curvature.tex)

## Direct tripartite signal comparisons in stationary and concave time threadings

The paper treats three ideal transitions in a stationary disk and finite partitions under a time-concavity condition. It specifies the clock traces allowed at the fixed collar and the conditions for closed network components.

[Read the PDF](stationary-concave-threadings.pdf) · [Editable LaTeX](stationary-concave-threadings.tex)

## Stable and calibrated tripartite webs in dynamical matter disks

The comparisons persist near specified static and moving-boundary configurations. Calibration gives further examples with threefold symmetry. A local construction computes how inserting a short third-color interval changes the comparison.

[Read the PDF](stable-calibrated-webs.pdf) · [Editable LaTeX](stable-calibrated-webs.tex)

## Six-endpoint stationary network in AdS₃

[Original numerical solver and controls](caterpillar_stationarity.py). For the boundary ordering A, B, C, A, C, B, the program constructs a connected four-junction geodesic network in the Poincaré patch. It solves the Lorentzian stationarity equations and reports the junctions, bulk segment lengths, force residual, separation tests and comparisons with a specified chain of cuts. Run `python3 caterpillar_stationarity.py` with NumPy installed. It prints one JSON object per case. The tripod and other analytic controls run first.

The final control pairs left parameters (0.1, 0.2, 0.01) with right parameters (0.01, 0.4, 0.1). Its renormalization-independent comparison with the two separate static solutions gives an absolute length discrepancy below 3 × 10⁻¹⁴ in the recovery run. The maximum scaled force residual is about 9.53 × 10⁻¹³. The smallest reported nonincident pair cosh is 1.9091883092, and the chain comparison minus the saddle length is 1.1187715767. The last digits can vary by platform.

These are floating-point checks for specified configurations. They supply reproducible controls for the stationary equations. Global minimality, admissibility for arbitrary boundary data and an entropy inequality all require separate arguments.

## Geometry checks and a corrected divider

[Solver tests, rational counterexamples and source guide](six-endpoint-geometry-checks.zip). At the paired-frame input a forest of two tripods costs less than the stationary tree. At the deformed input the tree fits the specified budget while that forest exceeds it. The supplement also reproduces the corrected missing divider for the B0 and C0 wedge tables and a rational finite-knot example. A pair of timelike points appears under linear interpolation in the latter example, limiting its certificate to the discrete model.

## When a balanced junction moves downhill

[Unequal-radius counterexample](unequal-radii.md) · [Reconstructed checker](unequal_radii_check.py). Four fixed spacelike directions remain force-balanced as two endpoint distances shrink. After optimizing the junction time, the spatial second derivative in direction (1, −2) changes from 11/3 to 559/60 − 3√3 − 2√7, about −1.171. This isolates exactly where the equal-radius assumption matters in the flat local calculation.
