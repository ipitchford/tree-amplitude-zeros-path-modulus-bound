# Exact certificate for an embedded planar zero

This supplement certifies an eleven-vertex tree configuration with amplitude zero in which every pair of nonincident straight edges is disjoint, incident edges are noncollinear, and all vertices are distinct. The computation uses exact arithmetic; it does not infer zero from a small decimal residual.

## Construction

Write v(theta)=(cos(theta),sin(theta)) and J(a,b)=(-b,a). For j=0,1,2 let

\[
z_j=v(j\pi/3),\qquad
u_j=v(j\pi/3+\pi/6+\epsilon),\qquad
v_j=v(j\pi/3+\pi/6-\epsilon),
\]

where 0<epsilon<pi/4 and cos(2epsilon)=9/10. Thus sin(2epsilon)=sqrt(19)/10. The tree has a root h, three neighbours y_j, and two leaves attached to every y_j. Subdivide the v_0 branch once by attaching one additional edge at its outer endpoint. The final edge spinor is

\[
w=\frac{v_0+\eta Jv_0}{\sqrt{1+\eta^2}}.
\]

Let n(a,b)=(2ab,a^2-b^2) for a real unit spinor. These are (x,z) coordinates in the plane y=0. Put

\[
x_h=0,\quad x_{y_j}=n(z_j),\quad
x_{u_j}=n(z_j)+n(u_j),\quad
x_{v_j}=n(z_j)+2n(v_j),
\]

and put the additional endpoint at x_{v_0}+n(w). Every displayed direction has positive edge length. The labels u_j and v_j in the coordinate formula denote the corresponding endpoint, not a spinor-valued position.

## Exact amplitude identity

The terminal two-edge contraction replaces Jv_0 by

\[
r=Jv_0+\omega(v_0,w)w
=\frac{(1+2\eta^2)Jv_0+\eta v_0}{1+\eta^2}.
\]

The total amplitude is linear in this terminal message. Direct contraction at the three degree-three vertices and then at the hub gives

\[
A(\eta)=\frac{F_0+F_1\eta+2F_0\eta^2}{1+\eta^2},
\]

where

\[
F_0=\frac{13821}{31250},\qquad
F_1=\frac{729513}{100000}\sqrt3+
\frac{66381}{500000}\sqrt{19}.
\]

The script derives both coefficients independently. It does not insert them into a numerical amplitude formula and compare rounded values.

For a reproducible exact derivation, work in Q(sqrt(3),sqrt(19)), whose ordered basis is 1,sqrt(3),sqrt(19),sqrt(57). Use raw root spinors

\[
Z_0=(2,0),\quad Z_1=(1,\sqrt3),\quad Z_2=(-1,\sqrt3),
\]

and raw base leaf spinors

\[
U=(\sqrt{57}-1,\sqrt{19}+\sqrt3),\qquad
V=(\sqrt{57}+1,\sqrt{19}-\sqrt3).
\]

Both have squared norm 80. Let T_j=2R(jpi/3), with R the ordinary two-dimensional rotation matrix. Set U_j=T_j U and V_j=T_j V, so their squared norms are 320. The unit spinors are Z_j/2, U_j/sqrt(320), and V_j/sqrt(320).

For each j, enumerate the six permutations of (JZ_j,U_j,V_j). Contract the latter two slots against JU_j and JV_j to obtain the base local message, or against JU_0 and V_0 at j=0 to obtain its linear coefficient. The hub entries are the alternating forms of Z_i with those messages. Each hub entry has normalising denominator 409600. The two three-by-three permanents therefore have denominator 409600^3. Exact multiplication in the four-dimensional field gives precisely F_0 and F_1 above.

Define eta to be the unique root of

\[
2F_0\eta^2+F_1\eta+F_0=0
\]

in (-17/500,-33/1000). The quadratic formula also gives

\[
\eta=\frac{-F_1+\sqrt{F_1^2-8F_0^2}}{4F_0}.
\]

The numerator of A(eta) is then exactly zero, and its denominator is strictly positive.

## Certified geometric validity

The script verifies these rational enclosures by squaring their endpoints:

\[
\frac{173205}{100000}<\sqrt3<\frac{173206}{100000},\qquad
\frac{435889}{100000}<\sqrt{19}<\frac{435890}{100000}.
\]

Rational interval evaluation shows that the quadratic has negative value at eta=-17/500 and positive value at eta=-33/1000. Its derivative 4F_0 eta+F_1 is strictly positive throughout that interval. This certifies existence and uniqueness of the selected root without a floating-point approximation.

The same rational intervals enclose all eleven coordinates. The script then checks all 55 unordered vertex pairs: for each pair, at least one coordinate interval is disjoint, so the points differ.

It also checks all 45 unordered edge pairs. Incident edges have a strictly positive or strictly negative orientation determinant, so they cannot overlap along a common ray. For each nonincident pair, both endpoints of one edge lie strictly on the same side of the supporting line of the other edge. These strict orientation certificates establish disjointness of the closed segments, including exclusion of endpoint-on-edge coincidences and collinear overlaps. The exact signs and the chosen supporting line are recorded in `results/verification.json`.

Run `python3 -B code/verify.py` from the package root, which imports `verify_nonoverlap.py`, or run `python3 -B code/verify_nonoverlap.py` directly. All verification uses Python's standard library, integer arithmetic, and exact rational intervals.
