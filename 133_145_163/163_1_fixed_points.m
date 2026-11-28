// "there are 4 fixed points of w on X.  These are CM points.  It turns out that we have a rational point R_0 and a closed point R_3 of degree 3."
// The fixed points of a diagonal +-1 involution are the points where all plus coordinates vanish or all minus coordinates vanish.

load "new_models.m"; 
load "common.m";

X, ws, _, NB, cusp := eqs_quos(163, []);
P := AmbientSpace(X); R := CoordinateRing(P);
assert Genus(X) eq 13 and ArithmeticGenus(X) eq 13 and Degree(X) eq 24;

plus, minus := PlusMinus(ws[1]);
assert #plus eq 6 and #minus eq 7;
assert Dimension(Scheme(P, DefiningEquations(X) cat [R.i : i in minus])) eq -1;
Z := Scheme(P, DefiningEquations(X) cat [R.i : i in plus]);
assert Dimension(Z) eq 0 and Degree(Z) eq 4 and IsReduced(Z);
dec := IrreducibleComponents(Z);
assert Sort([Degree(T) : T in dec]) eq [1, 3];
R0 := [T : T in dec | Degree(T) eq 1][1];
print "R_0 =", Points(R0);
print "R_3 is a closed point of degree 3";
