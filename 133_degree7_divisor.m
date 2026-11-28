// the divisor E (pullback of the node of the plane septic model of X_0^+(133)), the divisor D = E + 2C_1 + C_3 with h^0(D) = 2, and hence gon_Q = 7.

load "new_models.m";
load "common.m";

X, ws, _, NB, cusp := eqs_quos(133, []);
Q := Rationals(); 
P := AmbientSpace(X); 
R := CoordinateRing(P); 
IX := Ideal(X);
assert IsIrreducible(X);
// geometric genus = arithmetic genus, so the canonical model is smooth
assert Genus(X) eq 11 and ArithmeticGenus(X) eq 11 and Degree(X) eq 20;

// ---------------------------------------------------------------------------------
// The four rational cusps C_1,...,C_4 (as listed in the paper).
C := [[ 1,0, 1,0,0,0, 1,0,1,0,0], [-1,0,-1,0,0,0, 1,0,1,0,0], [-1,0, 1,0,0,0,-1,0,1,0,0], [ 1,0,-1,0,0,0,-1,0,1,0,0]];
assert Set([X!c : c in C]) eq {cusp} join {W(cusp) : W in ws};

// The Fricke involution w_133 is the one with quotient of genus 5.
w133 := InvolutionWithQuotientGenus(ws, 5);
plus, minus := PlusMinus(w133);
assert {4, 5, 6, 8} subset Set(minus);   // x6, x5, x8 - x4 are anti-invariant

// ---------------------------------------------------------------------------------
// The plane septic.  Ratios of anti-invariant forms are w_133-invariant, so (x6 : x5 : x8 - x4) factors through X_0^+(133).
P2 := ProjectiveSpace(Q, 2);
proj := [R.6, R.5, R.8 - R.4];
IB0 := Saturation(IX + ideal<R | proj>);                 // base locus of the projection
assert SchemeDegree(X, IB0) eq 6;
S := Curve(P2, DefiningEquations(Image(map<X -> P2 | proj>)));
assert Degree(S) eq 7;
assert Degree(X) - SchemeDegree(X, IB0) eq 2*Degree(S);  // X -> S has degree 2
node := S![1, 1, 0];
assert IsSingular(node) and IsNode(node);
print "plane septic model of X_0^+(133):", DefiningEquations(S)[1];
print "(1:1:0) is a node";

// ---------------------------------------------------------------------------------
// E := pullback of the node minus the cusp base locus. The node is cut out by the lines x = y and z = 0, i.e. by x5 - x6 and x8 - x4.
IFib := Saturation(IX + ideal<R | R.5 - R.6, R.8 - R.4>);
assert SchemeDegree(X, IFib) eq 10;                      // = 6 (base) + 4 (E)
IE := Saturation(ColonIdeal(IFib, IB0));
EE := Scheme(P, IE);
assert Dimension(EE) eq 0 and Degree(EE) eq 4 and IsReduced(EE);
assert [Degree(T) : T in IrreducibleComponents(EE)] eq [4];   // one closed point of degree 4
assert &and[not X!c in EE : c in C];

// The code describes E by the linear forms vanishing on it, i.e. by H^0(K - E). Riemann-Roch: h^0(K - E) = h^0(E) + 6, and h^0(E) = 1 since gon >= 7.
linE := LinearForms(R, IE);
assert #linE eq 7;
linE_paper := [R.1+2*R.10-2*R.11, R.2-R.10+5*R.11, R.3+R.6, R.4-R.8, R.5-R.6, R.7+2*R.8, R.9-R.11];
assert IE eq Saturation(IX + ideal<R | linE_paper>);     // same divisor as the paper's forms
print "H^0(K - E) is spanned by", linE_paper;

// ---------------------------------------------------------------------------------
// D := E + 2C_1 + C_3.
I2C1 := Saturation(IX + PointIdeal(R, C[1])^2);
assert SchemeDegree(X, I2C1) eq 2;
ID := IE meet I2C1 meet PointIdeal(R, C[3]);
assert SchemeDegree(X, ID) eq 7;
HD := LinearForms(R, ID);                                // basis of H^0(K - D)
assert #HD eq 5;
printf "h^0(K - D) = %o, so h^0(D) = 7 + 1 - 11 + %o = %o\n", #HD, #HD, 7 + 1 - 11 + #HD;

// ---------------------------------------------------------------------------------
// An explicit degree-7 function in L(D) (residual construction): pick a canonical divisor Z >= D, let Z' = Z - D; the hyperplanes through Z' cut out the pencil |D| (as K - Z' ~ D), and their ratio has degree deg K - deg Z' = 7.
IZ := Saturation(IX + ideal<R | HD[1]>);
assert SchemeDegree(X, IZ) eq 20;
IR := Saturation(ColonIdeal(IZ, ID));
assert SchemeDegree(X, IR) eq 13;
HR := LinearForms(R, IR); assert #HR eq 2;
d, b := PencilDegree(X, HR[1], HR[2]);
assert b eq 13 and d eq 7;
print "degree-7 function on X_0(133):", HR[1], "/", HR[2];
