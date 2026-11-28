// Mordell-Weil sieve with p = 3: "there are 17514 effective degree 6 divisors E over F_3 and exactly 3 of the divisors C + E have h^0 >= 2.  Of their mu-images, only one lies in the order-27 cuspidal subgroup, and it is 0.  Hence mu(M) = 0, i.e. w(M) ~ M."
// Logic.  mu(M) is torsion (paper), so it lies in J_0(163)(Q)_tors = <[0 - oo]> ~ Z/27 (Mazur), and reduction mod 3 is injective on it.  So red(mu(M)) lies in the reduction T of the cuspidal group and is one of the mu-images found here.
// Set PlainRR := true; to recompute every h^0 with RiemannRochSpace (slower).

load "new_models.m"; 
N := 163; 
ell := 3;
load "common.m";
load "sieve.m";

T := sub<CG | dc(CP[1] - CP[2])>;                         // reduction of <[oo - 0]>
assert #T eq 27;                                          // injective on the cuspidal group
assert count eq 17514;
assert #hits eq 3;
inT := [h : h in hits | h[2] in T];
assert #inT eq 1 and inT[1][2] eq CG!0;

