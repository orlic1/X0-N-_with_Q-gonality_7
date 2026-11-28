// small helpers shared by all scripts.  Load after new_models.m.
// Conventions.  eqs_quos(N,[]) returns the canonical model X of X_0(N) in P^(g-1), whose coordinates x_1,...,x_g are the cusp forms NB[1],...,NB[g], together with the Atkin-Lehner involutions ws.  In these coordinates every involution is diagonal with entries +-1, so "plus" coordinates are invariant differentials (pullbacks from the quotient curve) and "minus" coordinates are anti-invariant differentials.

// Indices of the +1 and -1 coordinates of an Atkin-Lehner involution W.
function PlusMinus(W)
    M := Matrix(W);
    plus  := [i : i in [1..Nrows(M)] | M[i,i] eq  1];
    minus := [i : i in [1..Nrows(M)] | M[i,i] eq -1];
    return plus, minus;
end function;

// The involution in ws whose +1 eigenspace has dimension d (= genus of the corresponding quotient curve).
function InvolutionWithQuotientGenus(ws, d)
    cand := [W : W in ws | #[i : i in [1..Nrows(Matrix(W))] | Matrix(W)[i,i] eq 1] eq d];
    assert #cand eq 1;
    return cand[1];
end function;

// All linear forms in the homogeneous ideal J.  If J is the ideal of a divisor D on a canonical curve, this is a basis of H^0(K - D) (hyperplanes through D).
function LinearForms(R, J)
    n := Rank(R);
    NF := Matrix(BaseRing(R), [[MonomialCoefficient(NormalForm(R.i, J), R.j) : j in [1..n]] : i in [1..n]]);
    B := KernelMatrix(NF);
    return [&+[B[i,j]*R.j : j in [1..n]] : i in [1..Nrows(B)]];
end function;

// Degree of the zero-dimensional subscheme of X cut out by the ideal J.
function SchemeDegree(X, J)
    return Degree(Scheme(AmbientSpace(X), J));
end function;

// The map (a : b) : X -> P^1 given by two linear forms on the canonical model. Returns (degree of the map, degree of the base divisor); the degree of the map is deg K_X - deg(base) (the "moving degree").
function PencilDegree(X, a, b)
    R := CoordinateRing(AmbientSpace(X));
    B := Scheme(AmbientSpace(X), Saturation(Ideal(X) + ideal<R | a, b>));
    assert Dimension(B) eq 0;
    return Degree(X) - Degree(B), Degree(B);
end function;

// Ideal of a point with nonzero first coordinate.
function PointIdeal(R, c)
    assert c[1] ne 0;
    return ideal<R | [c[1]*R.j - c[j]*R.1 : j in [2..Rank(R)]]>;
end function;
