load "Fp_gonality.m";

for pairs in {[133,3],[145,2]} do
    pairs;
    X:=X0NQuotient(pairs[1],[]);
    C:=ChangeRing(X,GF(pairs[2]));
    assert not HasFunctionOfDegreeAtMost(C, 6);
end for;

for pairs in {[283,2],[289,2],[307,2],[313,2],[317,2],[337,2]} do
    pairs;
    X:=X0NQuotient(pairs[1],[]);
    C:=ChangeRing(X,GF(pairs[2]));
    assert not HasFunctionOfDegreeAtMost(C, 7);
end for;

for triples in {[180,5,7],[198,2,5],[216,27,5],[218,2,3],[228,76,5],[244,61,5]} do
    triples;
    X:=X0NQuotient(triples[1],[triples[2]]);
    C:=ChangeRing(X,GF(triples[3]));
    assert not HasFunctionOfDegreeAtMost(C, 7);
end for;
