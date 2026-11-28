// X = X_0(145), Y = X_0^+(145), w = w_145, pi : X -> Y.
// "By Riemann-Hurwitz there are 8 ramification points.  The Magma code computes that R is a single reduced closed point of degree 8 and that h^0(R) = 2." Also used at the end of the proof: no cusp lies on R.
// The fixed points of a diagonal +-1 involution are the points where all plus coordinates vanish or all minus coordinates vanish.

load "new_models.m";
load "common.m";

X, ws, _, NB, cusp := eqs_quos(145, []);
Q := Rationals();
 P := AmbientSpace(X);
 R := CoordinateRing(P);
assert Genus(X) eq 13 and ArithmeticGenus(X) eq 13 and Degree(X) eq 24;

w145 := InvolutionWithQuotientGenus(ws, 5);             // X_0^+(145) has genus 5
plus, minus := PlusMinus(w145);
assert #plus eq 5 and #minus eq 8;

// fixed points
assert Dimension(Scheme(P, DefiningEquations(X) cat [R.i : i in minus])) eq -1;
Z := Scheme(P, DefiningEquations(X) cat [R.i : i in plus]);
assert Dimension(Z) eq 0 and Degree(Z) eq 8 and IsReduced(Z);
assert [Degree(T) : T in IrreducibleComponents(Z)] eq [8];       // one closed point
print "R is a single reduced closed point of degree 8";

// h^0(R): the linear forms through R form H^0(K - R)
HR := LinearForms(R, Saturation(Ideal(Z)));
printf "h^0(K - R) = %o, so h^0(R) = 8 + 1 - 13 + %o = %o\n", #HR, #HR, 8 + 1 - 13 + #HR;
assert #HR eq 6;

// no cusp lies on R
assert &and[not p in Z : p in [cusp] cat [W(cusp) : W in ws]];
print "no cusp lies on R";

