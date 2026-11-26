# Parity-constrained binary rectangles: a transfer theorem and exact order certificates

Let $a_w(n)$ count $n$-by-$w$ zero-one rectangles in which a zero is permitted precisely when both prefixes (strictly to its left and strictly above it) contain an even number of ones. A one is always permitted. Put $a_w(0)=1$. This is Hardin's [OEIS A183322](https://oeis.org/A183322).

**General theorem.** For every positive width $w$, the sequence obeys a monic integer recurrence of order $d=2^w$ whose last coefficient is a unit. Its generating function has only simple, real, nonzero poles. The order-$d$ characteristic recurrence has the first three lag coefficients given below (the third is relevant for $w\ge2$). The *least* possible order is exactly $d$ if and only if the first $d$-by-$d$ Hankel matrix is nonsingular.

**Finite-width theorem.** The least order over the rationals is $2^w$ for every $1\le w\le14$, including for recurrences required to hold only eventually. Exact rational generating functions for widths 1 through 9 are in [fractions](fractions). For widths 2 through 6 this proves the recurrences recorded as empirical in [A183314](https://oeis.org/A183314), [A183315](https://oeis.org/A183315), [A183316](https://oeis.org/A183316), [A183317](https://oeis.org/A183317), and [A183318](https://oeis.org/A183318). For widths 7 through 9 the corresponding entries are [A183319](https://oeis.org/A183319), [A183320](https://oeis.org/A183320), and [A183321](https://oeis.org/A183321).

**Open here.** Does the least order equal $2^w$ for every $w$? The results below do not establish nonsingularity for arbitrary width.

## 1. Transfer and real poles

A row starts with horizontal prefix parity 0 and a mask $p$ of the vertical prefix parities. Writing a one flips the current horizontal parity and the corresponding vertical bit. Writing a zero leaves both parities unchanged and requires both to be zero. For prescribed incoming and outgoing masks $p,q$, there is uniquely one candidate row, $p\mathbin{\mathrm{xor}}q$. Its zeros are legal exactly when $p,q$ have disjoint supports and, at every position where both vanish, the number of earlier differing bits is even. This criterion is symmetric in $p,q$.

Let $E_w$ and $O_w$ be the zero-one matrices of legal transitions with initial horizontal parity even and odd respectively, with the horizontal parity unrestricted at the end. Group masks by their first bit. Conditioning on the first cell gives

$$E_0=O_0=(1),\quad
 E_w=\begin{pmatrix}E_{w-1}&O_{w-1}\\ O_{w-1}&0\end{pmatrix},\qquad
 O_w=\begin{pmatrix}0&E_{w-1}\\ E_{w-1}&0\end{pmatrix}.$$

In particular both matrices are symmetric. For blocks of size $m$, swapping the two block columns in a matrix with block rows $(A,B)$ and $(B,0)$ gives determinant $(-1)^m\det(B)^2$ for the original matrix. The same formula applies when $A=0$. Induction now gives $\det E_1=-1$ and $\det E_w=1$ for $w\ge2$ (and the same for $O_w$).

With $e_0$ the empty-mask unit vector and $\mathbf1$ the all-ones column, we have
$$a_w(n)=e_0^t E_w^n\mathbf1,\qquad
F_w(x)=e_0^t(I-xE_w)^{-1}\mathbf1.$$
Cayley–Hamilton gives the recurrence with characteristic polynomial $\det(tI-E_w)$. Its constant coefficient is a unit. By real symmetry, $F_w$ is a sum of terms $c_\lambda/(1-\lambda x)$ over distinct real eigenvalues; invertibility excludes zero eigenvalues. Only terms with nonzero $c_\lambda$ contribute. In particular the least eventual order is the number of these visible eigenvalues: an exponential sum with distinct nonzero bases cannot satisfy a shorter eventual recurrence, by the Vandermonde determinant.

There is a unique dominant exponential term, with a positive coefficient. To see connectivity, the all-ones row always moves a mask to its complement. Starting from a mask containing a set of bits $S$, move to its complement, then append a row of all ones except at $S$. This deletes the bits $S$ in two moves provided its zeros have even horizontal prefix parity. This condition holds for a singleton in any odd-numbered column and for an adjacent pair starting at any odd-numbered column (columns numbered from 1). By symmetry these moves can also be reversed. To delete an occupied even column, first add its odd predecessor if absent, then delete the pair. Finally delete the remaining occupied odd columns singly. Every mask is connected to the empty one, which has a self-loop. Perron–Frobenius now gives a simple positive eigenvalue strictly larger in modulus than all others, and its positive eigenvector has nonzero overlap with both boundary vectors. In particular the ratio of consecutive counts tends to this eigenvalue for every fixed width.

## 2. Three coefficients for every width

Use the convention $a_w(n)=c_1 a_w(n-1)+c_2 a_w(n-2)+c_3 a_w(n-3)+\cdots$ for the characteristic recurrence. Define

$$S_0=1,\quad S_1=3,\quad S_w=S_{w-1}+4S_{w-2},$$
$$U_0=1,\quad U_1=4,\quad U_w=U_{w-1}+3U_{w-2}.$$

Then
$$c_1=1,\qquad c_2=(S_w-1)/2,\qquad c_3=(1-3S_w+2U_w)/6.$$

Indeed, the only diagonal one in $E_w$ is the empty mask. The second trace $\mathrm{tr}(E_w^2)$ counts the ones of $E_w$, by symmetry. Their number obeys the recurrence for $S_w$: the block formula gives the number in $E_{w-1}$ plus twice the number in $O_{w-1}$, and the latter number is twice the number in $E_{w-2}$.

For the third trace, choose an ordered triple of masks whose three pair transitions are legal. The masks are pairwise disjoint. Scan a column of the three masks at a time. It can be empty or occupied by just one of the three masks. Track the horizontal prefix parities for the three pairs. Starting from three even parities, an empty column preserves them, and any one of the three labels produces two odd parities. From two odd parities, only the label shared by the two odd pairs is legal; this returns to three even parities. Both types may terminate. Thus the total count obeys the recurrence for $U_w$, including widths 0 and 1. The claimed coefficients now follow from the first three Newton identities.

## 3. Exact minimality for widths 1 through 14

Put $H_{ij}=a_w(i+j)$ for $0\le i,j<d$. By the spectral expansion, $H=V\,\mathrm{diag}(c_\lambda)\,V^t$ on the visible eigenvalues, where $V_{i,\lambda}=\lambda^i$. Since $V$ has full column rank, $\mathrm{rank}(H)$ is precisely their number. Equivalently $H=K(e_0)^t K(\mathbf1)$ with $K(v)=[v,E_wv,\ldots,E_w^{d-1}v]$. The all-width conjecture therefore asks for *both* boundary vectors to be cyclic. Invertibility or symmetry of $E_w$ alone cannot supply this step.

The computed lower bound uses the prime 65521. Generate the first $2d$ terms directly from the local rule over the finite field and compute their linear complexity by Berlekamp–Massey. It equals $d$ in each of the fourteen cases. To see why this certifies the rational order, the minimal monic annihilator of the scalar sequence over the rationals divides the monic integer characteristic polynomial. Hence its coefficients are integers by Gauss's lemma. A rational annihilator of degree less than $d$ would provide a monic recurrence of the same degree after reduction modulo 65521, contradicting the finite-prefix calculation. The nonzero real exponential bases ensure that an eventual relation would already annihilate the sequence from the start.

A limitation of a natural induction is visible at width 4: the mod-2 prefix has complexity 12 rather than 16. Working modulo 65521 succeeds for the tested widths; this does not imply that the same prime works for every width.

A stronger sufficient condition is irreducibility of the characteristic polynomial over the rationals: the reduced denominator divides its reversal, and the pole at the Perron eigenvalue prevents a constant denominator. Exact integer factorisation with FLINT gives one irreducible factor, of multiplicity one, in every width from 1 through 9. Reproduce this optional observation with the [factorisation check](factor_check.py) (requires python-flint). An all-width proof of irreducibility would imply the minimal-order conjecture; reducibility alone would not refute minimality.

## 4. Verification and the width-two identity

The JSON files list coefficients of $P,Q$ in ascending powers with $Q(0)=1$ and $F=P/Q$ including the empty rectangle. Their denominators were obtained as reversed characteristic polynomials, and their numerators by convolution with initial terms. The verification is independent of how those candidate polynomials were found. The transfer representation gives an actual numerator of degree at most $d-1$ and denominator of degree at most $d$. Therefore two candidate and actual fractions with these degree bounds that agree through degree $2d-1$ are equal identically, by cross multiplication.

Run `python3 exact.py` to check all nine rational functions using only integer arithmetic and the standard library. Run `python3 probe.py {1..14}` in bash or zsh with NumPy installed to reproduce the order certificates. The modular code carries the two horizontal parities through each bit simultaneously. A one exchanges the parities and flips that bit; the sole additional transition preserves an even horizontal parity and a zero vertical bit. Signed 64-bit sums are safe in the stated width range (a dot product has at most $2d+1$ products smaller than $65521^2$).

In particular
$$F_2(x)=\frac{1+2x-x^3}{1-x-3x^2+x^3+x^4}.$$
This equals the generating function recorded for [A131246](https://oeis.org/A131246). It answers the cross-reference question in A183314: their terms are identical for $n\ge1$, with the additional empty-board term at $n=0$ for A131246. Subtract 1 from our fractions to use the positive-height convention of the OEIS strip entries.

Hardin introduced the arrays. The positive-height generating functions for widths 2 and 3 are credited to Colin Barker in OEIS. This note supplies derivations and finite certificates, without a claim of exclusive priority. Prepared with AI assistance (OpenAI Codex).
