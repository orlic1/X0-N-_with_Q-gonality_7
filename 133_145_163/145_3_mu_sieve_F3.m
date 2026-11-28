// Mordell-Weil sieve with p = 3: "there are 5750 effective degree 6 divisors E and exactly 7 divisors C + E have h^0 >= 2 over F_3.  Their mu-images are exactly the mu-images of the 4 rational cusps. Hence mu(M) = mu(P) over Q for some rational cusp P."
// Logic.  If M is a rational degree-7 divisor with h^0(M) >= 2, then mu(M) is torsion (paper), reduction mod 3 is injective on torsion, and red(M) ~ C + E for one of the divisors found here.  So red(mu(M)) is one of the mu-images below, all of which are reductions of mu(P) for rational cusps P.  No information about the rational torsion subgroup is needed.
// Set PlainRR := true; to recompute every h^0 with RiemannRochSpace (slower, ~2 min).

load "new_models.m";
N := 145; 
ell := 3;
load "common.m";
load "sieve.m";

print "mu of the 4 rational cusps:", cusp_mu;
assert count eq 5750;
assert #hits eq 7;
assert &and[h[2] in cusp_mu : h in hits];
assert {h[2] : h in hits} eq Set(cusp_mu);
