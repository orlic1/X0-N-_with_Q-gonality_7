// two facts about Y = X_0^+(163) (genus 6):
//  (a) Y is neither hyperelliptic nor trigonal [FurumotoHasegawa1999, HasegawaShimura1999].
//      Check: the canonical model of Y is cut out by quadrics (6 of them).  The quadrics through a trigonal canonical curve contain the scroll swept out by the lines through the trigonal fibres (and a plane quintic also needs cubics).
//  (b) Lemma: A := K_Y - U - B_3 is very ample of degree 9 and h^0(A) = 4.
//      The anti-invariant differentials (minus forms) correspond to H^0(K_Y - U); those vanishing on R_3 (hence on 2R_3) correspond to H^0(A).  The map Psi given by them is Phi_A o pi, its base divisor is exactly 2R_3, the image is a curve of degree 9 and arithmetic genus 6 with no singular points, so Phi_A is an isomorphism onto it.

load "new_models.m";
load "common.m";

X, ws, _, NB, cusp := eqs_quos(163, []);
Q := Rationals(); 
P := AmbientSpace(X); 
R := CoordinateRing(P); 
IX := Ideal(X); g := 13;
assert Genus(X) eq 13 and ArithmeticGenus(X) eq 13 and Degree(X) eq 24;
plus, minus := PlusMinus(ws[1]);
assert #plus eq 6 and #minus eq 7;

// ---------------------------------------------------------------------------------
// (a) canonical model of Y from the plus forms
Ycan := canonic([NB[i] : i in plus]);
assert Genus(Ycan) eq 6 and ArithmeticGenus(Ycan) eq 6 and Degree(Ycan) eq 10;
assert #DefiningEquations(Ycan) eq 6 and &and[TotalDegree(f) eq 2 : f in DefiningEquations(Ycan)];
print "(a) the canonical model of X_0^+(163) is cut out by 6 quadrics: not hyperelliptic, not trigonal";

// ---------------------------------------------------------------------------------
// (b) the very ample line bundle A
Z := Scheme(P, DefiningEquations(X) cat [R.i : i in plus]);      // fixed points R_0 + R_3
dec := IrreducibleComponents(Z);
R3 := [T : T in dec | Degree(T) eq 3][1]; IR3 := Ideal(R3);

// minus forms vanishing on R_3
NF := Matrix(Q, [[MonomialCoefficient(NormalForm(R.i, IR3), R.j) : j in [1..g]] : i in minus]);
BB := KernelMatrix(NF);
assert Nrows(BB) eq 4;                                            // h^0(A) = 4
forms := [&+[BB[j,h]*R.minus[h] : h in [1..#minus]] : j in [1..4]];
print "basis of H^0(A) as anti-invariant forms:", forms;

// base divisor of Psi is exactly 2R_3 = pi^* B_3, so |A| has no base points
IB := Saturation(IX + ideal<R | forms>);
assert IB eq Saturation(IX + IR3^2);
assert SchemeDegree(X, IB) eq 6;

// image: degree 9, arithmetic genus 6, smooth
Psi := map<X -> ProjectiveSpace(Q, 3) | forms>;
Yim := Image(Psi);
assert IsIrreducible(Yim) and Degree(Yim) eq 9 and ArithmeticGenus(Yim) eq 6;
assert Dimension(SingularSubscheme(Yim)) eq -1;

// 18 = deg K_X - deg 2R_3 = deg Psi * deg(image) = 2 * deg Phi_A * 9, so deg Phi_A = 1; a birational morphism onto a smooth curve is an isomorphism.
assert Degree(X) - SchemeDegree(X, IB) eq 2*Degree(Yim);
print "(b) A is very ample: Phi_A embeds X_0^+(163) as a smooth curve of degree 9 in P^3";

