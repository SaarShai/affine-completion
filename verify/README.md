# Stress test for nonadditive input

Run `bash run.sh` with C++20 and Python 3. No external packages or remote computers are needed. The [log](all.log) includes the witness and linear-set tests. The [direction test](rich.cpp) checks the general theorem where each occupied parallel in a determined direction has at least three points, over the four planes below. The search assumes neither additivity nor scalar closure.

| Field order | Candidate direction sets | Surviving sets | Sizes of largest extensions |
| --- | ---: | ---: | --- |
| 9 | 8 | 1 | 9 |
| 16 | 1,471 | 1 | 16 |
| 25 | 1,698,160 | 1 | 25 |
| 27 | 7,119,516 | 41 | 9 once, 27 forty times |

Counts are for normalized direction sets with a missing direction. They are not counts of point sets or projective equivalence classes.

## Why the test covers all the eligible inputs in these planes

An affine change of coordinates sends a noncollinear triple to the origin and the two coordinate units. Their slopes are compulsory. A missing direction bounds the number of points by the plane order q. Counting through any one point gives at least two other points per direction, so at most floor((q−1)/2) directions occur. The program tries all sets of slopes within those bounds.

For each slope set D, retain first the three compulsory points and all points joined to the three by slopes in D. Eliminate a point if any required direction lacks two other remaining points through it. If the point was compulsory, discard D. This elimination cannot delete an actual member of a qualifying set. We make no assumption about the form of a survivor. For each nonempty survivor containing the frame the program checks every pair for compatibility, tests closure under addition, finds all preserving scalars and compares their count with the minimum line size. Since the survivor is finite and additive those scalars form a subfield.

To test maximality, start with the frame and force in the other two members of every three-point line through a forced member in a required direction. Every point outside the survivor is shown incompatible with a forced member, including points removed by elimination. Therefore even individual admissibility gives exactly the survivor. For every surviving case either the forced points fill the survivor, or it is exactly the coordinate subplane over the scalar field. In the latter case the frame spans it. All its occupied lines have size equal to the scalar field order, so equality of the input and output minima requires the full subplane. In the forced case the input already fills the survivor. Thus the computation also tests the span and equality claims. When all directions occur, the extension is the whole plane and the frame spans it over the given field. An input minimum of q then forces the whole plane.

Field arithmetic uses a polynomial basis over the prime field and verifies inverses. No random sampling is used. These checks do not cover general field orders, higher-dimensional descent or the arbitrary-field proof.
