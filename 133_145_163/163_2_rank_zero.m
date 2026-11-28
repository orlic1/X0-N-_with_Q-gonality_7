// "J_0(163)(Q)^- is of rank 0." S_2(Gamma_0(163)) is new; the w_163 = -1 part is one Galois orbit of dimension 7. A nonzero winding element projection means L(f,1) != 0, hence analytic rank 0, hence rank 0 by Kolyvagin-Logachev / Kato.
// (The torsion J_0(163)(Q)_tors = <[0 - oo]> of order 27 is Mazur's theorem; its reduction mod 3 is checked in 163_3_mu_sieve_F3.m.)

N := 163;
M := NewSubspace(CuspidalSubspace(ModularSymbols(N, 2, 0)));
dimminus := 0;
for F in NewformDecomposition(M) do
    W := AtkinLehnerOperator(F, N);
    if W eq -IdentityMatrix(Rationals(), Dimension(F)) then
        assert not IsZero(WindingElementProjection(F));
        dimminus +:= Dimension(F);
        print "factor with w_163 = -1, abelian variety dimension", Dimension(F) div 2, ": L(f,1) != 0";
    else
        assert W eq IdentityMatrix(Rationals(), Dimension(F));
    end if;
end for;
assert dimminus eq 14;                                    // one 7-dimensional factor

