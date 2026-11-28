// "J_0(145)(Q)^- is of rank 0."
// The Fricke-minus part of J_0(145) is isogenous to the product of the new factors with w_145 = -1 and one copy of J_0(29) (the old part from level 29 contributes one copy to each eigenspace).  A nonzero winding element projection means L(f,1) != 0 for the factor, hence analytic rank 0, hence rank 0 by Kolyvagin-Logachev / Kato.

N := 145;
M := NewSubspace(CuspidalSubspace(ModularSymbols(N, 2, 0)));
dimminus := 0;
for F in NewformDecomposition(M) do
    W := AtkinLehnerOperator(F, N);
    if W eq -IdentityMatrix(Rationals(), Dimension(F)) then
        assert not IsZero(WindingElementProjection(F));
        dimminus +:= Dimension(F);
        print "new factor with w_145 = -1, abelian variety dimension", Dimension(F) div 2, ": L(f,1) != 0";
    else
        assert W eq IdentityMatrix(Rationals(), Dimension(F));
    end if;
end for;
assert dimminus eq 12;                                    // two 3-dimensional factors
for F in NewformDecomposition(CuspidalSubspace(ModularSymbols(29, 2, 0))) do
    assert not IsZero(WindingElementProjection(F));
    print "old factor J_0(29), dimension", Dimension(F) div 2, ": L(f,1) != 0";
end for;

