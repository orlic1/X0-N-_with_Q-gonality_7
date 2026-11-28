# The codes for the article "Modular curves $X_0(N)$ with gonality $7$" by P. Orlić
Programs in Magma and Sage used to determine the curves $X_0(N)$ with $\mathbb Q$-gonality equal to $7$. All files are Magma codes, except sage_X0N_PointCount.txt which is a Sage program.

- The folder X0N_PointCount is used in the proof of Proposition 2.3. It eliminates levels $N$ that have too many $\mathbb F_{p^2}$-rational points.
  - The file X0N_Ogg.m is just the application of Ogg's inequality.
  - The file sage_X0N_PointCount.sage counts points on $X_0(N)$ over $\mathbb F_{p^2}$ via traces of Frobenius.

- The folder Fp_gonality is necessary for Section 2.1. It gives lower bounds on the $\mathbb F_p$ gonality.
  - Fp_gonality.m is a slight modification of Maarten Derickx's file from the repository https://github.com/nt-lib/gonality_bounds/tree/main The only changes are conversions of intrinsics into functions to enable inline Magma computations.
  - Computation.m is an application of this file for the levels $N$ in Propositions 2.4 and 2.5. Note that the levels 170-277 from Proposition 2.4 are not here because they were already solved in the repository https://github.com/orlic1/gonality_X0/tree/main/Fp_gonality for the paper "Gonality of the modular curve $X_0(N)$".
 
- The folder 133_145_163 contains proofs for levels $133,145,163$. The files there follow the steps in Section 3. The diagonal models for these 3 curves are obtained via Philippe Michaud-Jacobs's file new_models.m, the same models used in the paper "Gonality of the modular curve $X_0(N)$".
