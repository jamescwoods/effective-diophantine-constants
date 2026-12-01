# A scalar Laurent obstruction and the necessary deletion

Let f(x)=N(x)/xⁿ, where N is an integer polynomial of degree D≥n, every root belongs to [1,3], and the coefficient N_j=[x^j]N is divisible by 3^(n−j) for j<n. This includes any termwise normalization of an integer Laurent integral ∫₁³ f(x)dx/x. Let T=max_[1,3]|f(x)|, B=|N_n|, and ℓ=max(n,D−n), C=lcm(1,…,ℓ). For all D≥2^46 we prove

    log(C B)+4.235 log(C T) > 0.00005636 D.

Thus full-lcm clearing, the physical uniform error estimate, and even the *actual* residue coefficient cannot certify linear exponent 4.235 (irrationality exponent 5.235). This covers arbitrary degree ratio and every multiset of real roots in [1,3]. Furthermore, replacing C by C/Δ forces log Δ/D>0.00848630 to beat the linear exponent 4.110037083 within this method. Cancellation inside the signed integral remains a different possibility. If D<n the simple-pole coefficient is zero.

Write f(x)=∑ a_j x^j. The divisibility assumed means each coefficient in f(3/x) is integral. The Laurent product f(x)f(3/x) is invariant under x↔3/x and therefore is P(4−x−3/x) for an integer P of degree D: coefficients on paired powers satisfy b_(−j)=3^j b_j, and x^j+(3/x)^j is the integral recurrence U₀=2, U₁=x+3/x, U_j=U₁U_(j−1)−3U_(j−2). Its top Laurent coefficient is nonzero because N(0)≠0. As x traverses [1,3], z=4−x−3/x covers [0,4−2√3]⊃[0,1/2]. Thus |P|≤T² on [0,1/2].

The strictly positive rational ∫₀^(1/2)P(u)²du has denominator dividing 2^(2D+1) lcm(1,…,2D+1) by termwise integration. Its size is at most T⁴/2. Therefore log T≥−(2D log2+ψ(2D+1))/4. No assumption about the degree of a near-optimal numerator enters this argument.

Write α=n/D. All N roots have the same sign. AM–GM on their (D−n)-fold products gives B≥binom(D,n)|lc N|^α |N(0)|^(1−α)≥binom(D,n) 3^{n(1−α)}. The nth binomial probability at parameter α is maximal, as is seen by the adjacent-term ratio. Its mass is at least 1/(D+1), proving log binom(D,n)≥D H(α)−log(D+1) with natural-log binary entropy H.

For D≥2^46, both ℓ≥D/2 and 2D+1 exceed e^30. Table 8, Appendix B (printed p.26), Broadbent–Kadiri–Lumley–Ng–Wilk, arXiv:2002.11068v2, gives |ψ(x)/x−1|≤2.87549×10⁻⁷ at x≥e^30. Allow ε=10⁻⁶. The divided-by-D budget at trial exponent μ is at least

    (1+μ)(1−ε)max(α,1−α)+H(α)+α(1−α)log3
     −μ(log2+1+ε)/2 − log(D+1)/D − μ(1+ε)/(4D).

On [0,1/2] and [1/2,1] it is concave, so exact checks at 0,1/2,1 suffice. Both error terms attain their worst case at D=2^46. direct_floor.py supplies rational logarithm enclosures, tests arbitrary termwise normalized examples at every index 1..8, and independently checks integrals for n=1,2 to 130 decimal places on eleven examples. To see the necessary deletion, replacing C by C/Δ subtracts (1+μ)log Δ from the left side. The strict bounds hold without an asymptotic saddle or any nonvanishing hypothesis on individual integrals.

Source: https://arxiv.org/pdf/2002.11068 , Table 8, row 30. The q-independent strong-form literature benchmark is Bondareva–Luchin–Salikhov (2018), Theorem 1, 4.116201, for 1, log 2, log 3. The two obstructions concern specific estimators and do not assert a lower bound on the irrationality measure of log 3 itself.
