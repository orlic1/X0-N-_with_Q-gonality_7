// the computation behind the Mordell-Weil sieve for N = 145 and N = 163. This is a script fragment: load it after assigning N and ell (and optionally PlainRR := true).  It is shared by 145_5_mu_sieve_F3.m and 163_4_mu_sieve_F3.m, which contain the actual arguments.
// What it does.  Let X be the reduction of X_0(N) mod ell, w = w_N and P0 = the reduction of a fixed rational cusp.  Every degree-7 divisor class with h^0 >= 2 contains a divisor P0 + E with E >= 0 of degree 6.  The script runs through all effective F_ell-divisors E of degree 6, finds those with h^0(P0 + E) >= 2 and records  mu(P0 + E) = (P0 + E) - w(P0 + E)   in Pic^0(X)(F_ell) (the "undoubled" mu, not 2*mu).
// Output (global variables):
//   X, w, CP      the curve over F_ell, the Fricke involution, the cusp places
//                 (CP[1] = P0 is the fixed cusp)
//   CG, dc        Pic^0(X)(F_ell) and the map from divisors to CG
//   cusp_mu       [mu(C) : C in CP]
//   count         number of divisors E tested
//   hits          sequence of <place indices of P0+E, mu(P0+E), h^0(P0+E)>

if not assigned PlainRR then 
	PlainRR := false;
end if;
k := GF(ell); 
Q := Rationals();
XQ, ws, _, NB, cusp := eqs_quos(N, []);
g := Genus(XQ); 
assert g eq 13;
assert N mod ell ne 0;                                   // good reduction at ell
RQ := CoordinateRing(AmbientSpace(XQ));
ee := [LCM([Denominator(c) : c in Coefficients(f)])*f : f in DefiningEquations(XQ)];

// ---------------------------------------------------------------------------------
// 1. The curve over F_ell.
// Speed-up only: change coordinates so that a known degree-8 function becomes x_1/x_g. Then the function field Magma builds is an extension of degree <= 8 of F_ell(x), which makes Places / RiemannRochSpace / ClassGroup much faster.  The degree-8 function comes from the genus-6 quotient by ws[1] (for N = 163 this is the function of 163_1_upper_bound.m).
u := [i : i in [1..g] | Matrix(ws[1])[i,i] eq 1];
assert #u eq 6;
jet := Matrix(Q, [[Coefficient(NB[i], h) : i in u] : h in [1..3]]);
BB := KernelMatrix(Transpose(jet)); 
assert Nrows(BB) eq 3;
forms := [&+[BB[j,h]*RQ.u[h] : h in [1..#u]] : j in [1..3]];
if N eq 145 then 
	numer := forms[2]; 
	denom := forms[3];
else 
	numer := forms[1] - 3*forms[2]; 
	denom := forms[3] - forms[2]; 
end if;
numer *:= LCM([Denominator(c) : c in Coefficients(numer)]);
denom *:= LCM([Denominator(c) : c in Coefficients(denom)]);
va := Vector(k, [k!MonomialCoefficient(numer, RQ.i) : i in [1..g]]);
vb := Vector(k, [k!MonomialCoefficient(denom, RQ.i) : i in [1..g]]);
mid := [];
for v in Basis(VectorSpace(k, g)) do
    if v notin sub<VectorSpace(k, g) | [va, vb] cat mid> 
	then Append(~mid, v); 
    end if;
end for;
TT := Transpose(Matrix([va] cat mid cat [vb])); 
assert Determinant(TT) ne 0; Ti := TT^-1;
PP<[xx]> := ProjectiveSpace(k, g-1);
old := Eltseq(Vector(xx)*ChangeRing(Ti, CoordinateRing(PP)));
X := Curve(PP, [Evaluate(f, old) : f in ee]);
assert IsIrreducible(X) and ArithmeticGenus(X) eq g and Degree(X) eq 2*g-2;
AFF := AlgorithmicFunctionField(FunctionField(X));
assert Genus(AFF) eq g and Degree(AFF) le 8;

// ---------------------------------------------------------------------------------
// 2. Fricke involution, cusps, Picard group.
WM := Ti*ChangeRing(Matrix(ws[#ws]), k)*TT;              // ws[#ws] = w_N
wx := Eltseq(Vector(xx)*ChangeRing(WM, CoordinateRing(PP)));
w := iso<X -> X | wx, wx>;
csQ := [cusp] cat [ww(cusp) : ww in ws];                 // all rational cusps
CP := [Place(X!Eltseq(Vector(k, [k!x : x in Eltseq(p)])*TT)) : p in csQ];
CG, _, dc := ClassGroup(X);
cusp_mu := [dc(Divisor(p) - Divisor(Place(w(RepresentativePoint(p))))) : p in CP];

// ---------------------------------------------------------------------------------
// 3. Places of degree <= 6 and a fast h^0 test.
ps := [];
for d in [1..6] do 
    pd := Places(X, d); 
    ps cat:= pd; 
    printf "places of degree %o: %o\n", d, #pd; 
end for;
ds := [Degree(p) : p in ps];
P0 := CP[1]; idx0 := Index(ps, P0); 
assert idx0 gt 0;
FX := FunctionField(X); 
XR := CoordinateRing(AmbientSpace(X));

// Linear conditions (over F_ell) for a linear form to vanish to order >= m at the place p.  On the canonical model h^0(K - D) = g - rank(conditions of D), so for deg D = 7 Riemann-Roch gives h^0(D) = 7 + 1 - g + (g - rank) = 8 - rank.
function Block(p, m)
    rp := Eltseq(RepresentativePoint(p)); 
    de := Degree(p);
    j := Min([j : j in [1..#rp] | rp[j] ne 0]);
    if m eq 1 then
        VV, pm := VectorSpace(Universe(rp), k);
        return Matrix(k, [[pm(rp[l])[i] : l in [1..g]] : i in [1..de]]);
    end if;
    CC, cm := Completion(FX, p : Precision := m + 2);
    vs := [cm(FX!(XR.l/XR.j)) : l in [1..g]];
    VV, pm := VectorSpace(BaseRing(CC), k); 
    assert Dimension(VV) eq de;
    return Matrix(k, [[pm(Coefficient(vs[l], h))[i] : l in [1..g]] : h in [0..m-1], i in [1..de]]);
end function;

// ---------------------------------------------------------------------------------
// 4. Run through all E >= 0 of degree 6 (places in nondecreasing index order).
blocks := AssociativeArray(); muvals := AssociativeArray(); count := 0; hits := [];
procedure Walk(D, ids, remaining, first, ~blocks, ~muvals, ~count, ~hits)
    if remaining eq 0 then
        count +:= 1; allids := [idx0] cat ids;
        if PlainRR then
            h0 := Dimension(RiemannRochSpace(D + P0));
        else
            rows := [];
            for id in Sort(SetToSequence(Set(allids))) do
                m := #[j : j in allids | j eq id]; key := <id, m>;
                if not IsDefined(blocks, key) then 
			blocks[key] := Block(ps[id], m); 
		end if;
                rows cat:= Rows(blocks[key]);
            end for;
            h0 := 8 - Rank(Matrix(rows));
        end if;
        if h0 ge 2 then
            if not PlainRR then 
		assert Dimension(RiemannRochSpace(D + P0)) eq h0; 
	    end if;
            c := CG!0;
            for id in allids do
                if not IsDefined(muvals, id) then
                    p := ps[id];
                    muvals[id] := dc(Divisor(p) - Divisor(Place(w(RepresentativePoint(p)))));
                end if;
                c +:= muvals[id];
            end for;
            Append(~hits, <allids, c, h0>);
            print "PENCIL", allids, "h0", h0, "mu", c;
        end if;
        if count mod 1000 eq 0 then 
		print "PROGRESS", count, #hits;
	end if;
    else
        for id in [first..#ps] do
            if ds[id] gt remaining then 
		break; 
	    end if;
            Walk(D + ps[id], ids cat [id], remaining - ds[id], id, ~blocks, ~muvals, ~count, ~hits);
        end for;
    end if;
end procedure;
Walk(DivisorGroup(X)!0, [], 6, 1, ~blocks, ~muvals, ~count, ~hits);
printf "searched %o divisors P0 + E, found %o with h^0 >= 2", count, #hits;
