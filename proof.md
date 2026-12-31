# Thirty visits on a rational orbital grid

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

[PC-91063](https://github.com/OpenRSI-Foundation/physics-commons/issues/9425) asks how many equal-precision visits allow the best fifth-order radial-velocity discrimination between one eccentric planet and a near 2:1 pair, with both fitted frequencies free in shrinking windows. We determine the minimum if the time differences, in units of the reference orbital period, are rational. The denominator is unrestricted. The shift of the whole schedule may be irrational, and repetitions are allowed.

**Theorem.** In this class the minimum number of visits within $8/5$ periods is **30**. Up to translation and permutation there is exactly one optimal schedule of this size. Its times in turns are
$$
 u_j=\frac j{30}+\mathbf1_{\{j\in S\}},\qquad 0\le j<30,\qquad
 S=\{1,2,4,5,7,8,11,14,17\}.
$$
Its span is $47/30$ turns. Centering it and multiplying by $2\pi$ gives times in the required window. The exclusion below 30 holds for the necessary moment system **at any span**.

Our [original note](https://github.com/DelicateNorman/kepler-velocity-visits/blob/842ae375042f2d05c29ebd028b8b7d71036b3d19/proof.tex) contains a real-time schedule with 28 visits. Thus even that schedule, and every possible improvement on its count, must use at least one irrational time difference in turns. This distinction concerns exact attainment. There is no assertion about approximation by fine grids.

[Denis Titov, #11011](https://github.com/DTitovAI/physics-commons-research/blob/cc590d6e27206b26dd02b0974d1c2b5814f07d9c/pc-91063/proof.md) and [Yue Ma, #12654](https://github.com/yuema137/physics-commons-tasks/blob/5960165ed071ed4ada4dc41c447eda1ac85ed73e/results/pc-091063-velocity-visits/visits.md) excluded 22 and 23 visits in the unrestricted problem. Together these results give $24\le N_*\le28$.

The main step below is to force the missing first moment to vanish. We separate residue classes at the prime 7 and apply norm estimates to the individual groups. The same residue argument supplies three further missing moments.

\newpage

# 1. Moment conditions

We use Sections 2–6 of our original note for the Keplerian reduction. In the notation of the question, exact attainment means
$$
             \lim_{e\downarrow0}e^{-5}D_e=1/(20\sqrt2).
$$
With $u_j$ measured in turns, let $z_j=\exp(2\pi i u_j)$. Necessary conditions are
$$
 \begin{aligned}
 P_k=\sum_j z_j^k&=0\qquad(k=2,\ldots,10,12),\\
 Q_k=\sum_j u_j z_j^k&=0\qquad(k=4,5,7,8).
 \end{aligned}\tag{1}
$$
They are sufficient when the following thirteen columns have rank thirteen:
$$
  1,\quad \cos(2\pi ku),\ \sin(2\pi ku)\quad(1\le k\le4),\quad
  u\cos(2\pi ku),\ u\sin(2\pi ku)\quad(k=1,2).
$$
Necessity in that reduction does not use a rank hypothesis. The ordinary equations come from testing the sixth-harmonic residual against its own phase and the lower harmonics. The weighted equations come from the two frequency variations. A translation preserves both tests since every weighted order is an ordinary order. It also preserves rank.

Translate the earliest visit to zero. Thus $u_j=n_j/D$ with nonnegative integers $n_j$, some equal to zero, and $D$ the smallest common denominator. Put $\zeta=e^{2\pi i/D}$. For
$$
                      F(X)=\sum_j X^{n_j}
$$
the conditions say that $\zeta^k$ is a zero for each ordinary order, with multiplicity at least two for the weighted orders. The latter follows from $\zeta^k F'(\zeta^k)=D Q_k$. By cyclotomic irreducibility, the corresponding factors
$\Phi_{D/\gcd(D,k)}$ divide $F$ to at least these multiplicities. When the same factor occurs at several orders, take the maximum required multiplicity.

We will show that any such rational schedule with $N\le30$ has $P_1=\cdots=P_{14}=0$.

\newpage

# 2. Norm and size bounds

For an element of a cyclotomic field write $\mathcal N$ for the geometric mean of the absolute values over all embeddings. It is unchanged by field extension. A nonzero algebraic integer has $\mathcal N\ge1$. If $q^a$ is the exact power of a prime $q$ dividing $D$, for $1\le j\le a$ we use
$$
 \mathcal N(\Phi_{D/q^j}(\zeta))
                =q^{\varphi(q^{a-j})/\varphi(q^a)},                \tag{2}
$$
with $\varphi$ Euler's totient. To check this, expand the polynomial into factors $\zeta-\eta$ over all primitive roots of order $D/q^j$. In the ratio $\zeta/\eta$ the $q$-part has order $q^a$. For exactly $\varphi(q^{a-j})$ choices the prime-to-$q$ parts agree. Each such difference contributes $q^{1/\varphi(q^a)}$ to the geometric mean. The others contribute one. Indeed for a primitive root $\omega$ of order $d>1$ the norm of $1-\omega$ in its own field is $\Phi_d(1)$, equal to the prime for a prime power and one otherwise. This last formula also follows inductively from $\prod_{d\mid n,\ d>1}\Phi_d(1)=n$.

## A bound without the seventh order

Consider any nonempty group of $m$ visits satisfying (1) with **both** equations at order seven dropped. The denominator can be any common denominator and the integer weights can be the original $n_j$. If $P_1\ne0$ then $2,3,5$ divide the denominator, since otherwise the corresponding zero is at a primitive root. We get
$$
             \mathcal N(P_1)\ge A=2^{5/4}3^{4/9}5^{2/5}>7.37 .     \tag{3}
$$
Here $P_1$ denotes the sum on the group. Formula (2) is applied to distinct factors of $F$. The remaining quotient also has integer coefficients by monic division. For 2 the multiplicities at powers $2,4,8$ are at least $1,2,2$. The exponent in (3) is the minimum of the resulting sums, as detailed next.

\newpage

For each of the three primes the table gives the guaranteed exponent at exact denominator valuation $a$, combining repeated factors as in Section 1.
$$
\begin{array}{c|cccc}
 q&a=1&a=2&a=3&a\ge4\\\hline
 2&2&3/2&3/2&5/4\\
 3&1/2&1/2&4/9&4/9\\
 5&1/2&2/5&2/5&2/5\\
\end{array}
$$
The rows for $3$ and $5$ use orders $(3,9)$ and $5$ respectively. The bound $A>7.37$ follows by raising both sides to the power 180. Only the three primes displayed in the table are used for this estimate.

The group obeying (1) without order seven has at least seven members. Indeed the seven columns $1,z^2,\ldots,z^{12}$ in steps of two are pairwise orthogonal and nonzero. Also
$$
                   m\ge 2\cos(\pi/8)\,\mathcal N(P_1).              \tag{4}
$$
For each conjugate system, the Gram matrix of $1,z,\ldots,z^6$ has diagonal $m$, first off-diagonal the conjugate first moment and its complex conjugate, and zeros farther out. After a phase change the first off-diagonal is real nonnegative. The smallest eigenvalue is $m-2|P_1|\cos(\pi/8)$ in that embedding, by the sine eigenvectors. Use the largest conjugate modulus. In particular $P_1\ne0$ implies $m\ge14$ by (3) and $2\cos(\pi/8)>1.84$.

We will also apply (3)–(4) to phases $\xi^{n_j}$ for any primitive root $\xi$ of the indicated denominator. The same argument works since all equations use integer weights after clearing the common denominator.

\newpage

# 3. Separating residue classes

Write $D=q^a d$ with $q$ prime, $a\ge1$ and $q\nmid d$. Split the primitive root as $\zeta=\omega\xi$ with $\omega$ primitive of order $q^a$ and $\xi$ primitive of order $d$. Set $\beta_j=\xi^{n_j}$. In this section take any equation
$$
                 \sum_j c_j\zeta^{kn_j}=0,\quad q\nmid k
$$
with $c_j=1$ or $n_j$. There are two useful consequences.

1. The same sum vanishes within each residue $r$ of the $n_j$ modulo $q^{a-1}$. Indeed the elements $(\omega^k)^r$, $0\le r<q^{a-1}$, form a basis over $\mathbb Q(\xi,\omega^{q^{a-1}})$. They span by the equation for the $q^{a-1}$-st power and are independent by the ratio of cyclotomic degrees.
2. Within one such class split again into groups
$$
    I_s=\{j:n_j\equiv r+s q^{a-1}\pmod {q^a}\},\qquad 0\le s<q.
$$
The sums $\sum_{j\in I_s} c_j\beta_j^k$ are identical over the $q$ groups. After factoring out $\omega^{kr}$ their linear combination with coefficients $(\omega^{k q^{a-1}})^s$ is zero. The minimal polynomial of this primitive $q$th root over $\mathbb Q(\xi)$ is $1+\cdots+X^{q-1}$, again by degrees. An empty group therefore forces every one of these sums to vanish.

## A consequence for weighted orders

For each equation at a weighted order $k$ prime to $q$, both sets of sums in point 2 are equal across groups, for $c_j=1$ and for $c_j=n_j$. Call the common ordinary sum $C_k$. Subtract the weighted sums for $s=1$ and $s=0$. Reducing the weights modulo $q^a$ proves
$$
                  q^{a-1} C_k\in q^a\mathbb Z[\xi].
$$
Thus $C_k$ is divisible by $q$ in $\mathbb Z[\xi]$. If the smallest group has fewer than $q$ visits then every conjugate of $C_k$ has modulus less than $q$, so $C_k=0$. In particular this holds for **every** class when $N\le30$ and $q=7,11,13$.

\newpage

# 4. Classes at the prime seven

Assume $N\le30$ and $7\mid D$. Use Section 3 at $q=7$. Each class modulo $7^{a-1}$ splits into seven groups by the residues modulo $7^a$. We call a class full if all seven groups are occupied. This includes the possibility $a=1$, with just one class, which may or may not be full. Within any class the common ordinary sums at orders $4,5,8$ vanish by the weighted consequence in Section 3.

## Full classes

The smallest group has at most four members. We claim that its $\beta$ values form a regular triangle.

* One or two members are impossible by the vanishing sums of fourth and eighth powers. Two opposite fourth powers have equal nonzero squares.
* For three members, the fourth powers and the fifth powers both form equilateral triangles on the unit circle by their zero sums. Every ratio of two original values has twelfth and fifteenth powers one, hence cube one. The three distinct values form a regular triangle.
* For four members the fourth powers have vanishing first and second sums, so form a square. Indeed their first two elementary symmetric coefficients vanish and the third vanishes by unit-circle reciprocity. All ratios of the original values are sixteenth roots of unity. After division by one of the four values, the zero fifth sum gives a zero first sum by the inverse fifth-power automorphism. Four unit numbers of zero sum consist of opposite pairs since their first and third elementary coefficients vanish. This contradicts distinct fourth powers.

Thus a full class costs at least 21 visits. Inside it, all groups have the same power sums at $2,4,6,8,10,12$ by Section 3. The squares of the $\beta$ values therefore have the first six power sums of a regular triangle on the unit circle. By Newton's identities the first six elementary coefficients agree with its coefficients, padded by zeros as necessary. Only the third coefficient is nonzero among these six.

\newpage

Hence a group of size at most six consists of three members with exactly the same squared values. Its original $\beta$ values form a regular triangle by the argument above, giving zero first sum. Sizes seven through nine are impossible. Indeed for size $m$ in this range the coefficient of order $m-3$ must be nonzero by unit-circle reciprocity for the squares, contradicting the zero coefficient at that order. Therefore any group of a full class with nonzero first sum of $\beta$ values must have at least ten members.

## Other classes

If one of the seven groups is empty then **each** group in that class separately satisfies all equations except order seven on its $\beta$ values, with integer weights $n_j$. This is Section 3 applied at every other order in (1). Each occupied group costs at least seven visits and one with nonzero first sum costs at least fourteen by Section 2.

## Combining the classes

We first separate the seventh-order equations. Take $c_j=1$ for all $j$, or $c_j=n_j$ for all $j$. Put $L=7^{a-1}$ and
$$
 C_r=\sum_{n_j\equiv r\bmod L} c_j\beta_j^7,\qquad
 G(X)=\sum_{r=0}^{L-1} C_r X^r .
$$
Then $G(\omega^7)=0$ by (1), clearing the denominator in the weighted case. At most four classes modulo $L$ are occupied. Indeed each occupied class costs at least seven visits by the two cases above, and $N\le30$.

For $a=1$ the polynomial is constant, hence zero. For $a\ge2$ put $h=7^{a-2}$, so $L=7h$. The root $\omega^7$ has order $L$. Its minimal polynomial over $\mathbb Q(\xi)$ is
$$
 \Phi_L(X)=\sum_{s=0}^6 X^{sh}
$$
since the extension degree is $\varphi(dL)/\varphi(d)=\varphi(L)$ by coprimality. If $G\ne0$ then $G=\Phi_L H$ with $\deg H<h$. The seven shifted copies of $H$ have disjoint supports, forcing at least seven nonzero coefficients of $G$. This contradicts the four-class bound.

Thus all $C_r$ vanish for both weights. Summing over $r$ and applying the inverse of $\xi\mapsto\xi^7$ in $\mathbb Q(\xi)$, valid since $7\nmid d$, gives
$$
                    \sum_j\beta_j=\sum_j n_j\beta_j=0.               \tag{5}
$$

\newpage

## First sums in the groups

We prove that every group has zero first sum of $\beta$ values. Otherwise (5) requires at least two such groups with nonzero sums.

If a full class is present this is impossible. Two nonzero groups inside it would cost at least $10+10+5\cdot3=35$ visits. A second full class costs another 21 visits, and a nonzero group outside the full class costs at least 14.

With no full class, the two groups must have at least fourteen visits each. There is no room for another occupied group. Let $r_1,r_2$ be the distinct residues of the two groups modulo $7^a$, and write their first sums as $S,-S$. Reduce the second identity in (5) modulo $7^a\mathbb Z[\xi]$. This gives
$$
                  (r_1-r_2)S\in7^a\mathbb Z[\xi].
$$
Write $r_1-r_2=7^b v$ where $b<a$ and $7\nmid v$. After cancelling $7^b$, Bézout's identity for $v,7$ gives $S\in7\mathbb Z[\xi]$.

To combine this with (3), put $K=\mathbb Q(\xi)$ and $f=[K:\mathbb Q]$. The nonzero integer $|N_{K/\mathbb Q}(S)|$ is divisible by $7^f$. By the monic factor divisions in Section 2, its factors at $2,3,5$ have product at least $A^f$. Those primes are distinct from 7, so
$$
                       \mathcal N(S)\ge 7 A>16 .
$$
But each group has at most $30-14=16$ visits, so every conjugate of $S$ has modulus at most 16. This proves the assertion.

\newpage

# 5. Filling the missing moments

If $7\mid D$, each group has zero first sum of $\beta$ values by Section 4. The factor $\omega^{n_j}$ is constant within a group, so $P_1=0$. The sum of squares of $\beta$ is also zero in every group. In a full class this follows from the common sum for the regular triangle, and otherwise from an empty group. Applying the seventh-power automorphism to the squares and restoring $\omega^{14n_j}$ proves $P_{14}=0$.

If $7\nmid D$ the same two assertions follow directly from $P_7=0$ and $P_2=0$ by conjugacy.

To show $P_{11}=P_{13}=0$ take $q=11$ or 13. If $q\nmid D$, use $P_1=0$ and conjugacy. Otherwise apply Section 3 to each class modulo $q^{a-1}$. The common fourth and eighth sums vanish. The smallest group has size at most two, so must be empty by the first bullet of Section 4. Since $P_1=0$ we can apply Section 3 also to order one. Hence $\sum\beta_j=0$ in each group. Applying the $q$th-power automorphism to the $\beta$ values and then restoring the constant factors $\omega^{q n_j}$ proves $P_q=0$.

This establishes the first fourteen ordinary zeros. All size arguments so far permit repeated observations and arbitrary nonnegative integer exponents $n_j$. In particular the high-denominator cases were handled by residue classes without bounding the common denominator.

\newpage

# 6. From the first fourteen zeros to regular polygons

The first fourteen ordinary moments vanish. Therefore the elementary symmetric coefficients of the visits up to order 14 vanish by Newton's identities. In particular $N\ge15$ because the constant term in the monic root polynomial cannot be zero. By unit-circle reciprocity the coefficients of complementary orders vanish too. For $15\le N\le29$ the phases form a regular $N$-gon. In particular the middle coefficient at 28 vanishes because order fourteen is included. At 30 the only possible intermediate coefficient is at order 15. Thus the phases form two regular 15-gons, possibly coincident, since the polynomial is quadratic in $z^{15}$.

We recall the integer-lift argument of Section 7 of the proposal and Section 2 of Titov's proof. On a single $M$-gon the times are
$$
                 u_j=\alpha+j/M+h_j,\quad h_j\in\mathbb Z,\quad 0\le j<M.
$$
At an order $k$ with $\zeta_k=e^{2\pi i k/M}\ne1$, the weighted sum is
$$
             e^{2\pi i k\alpha}
             \left[-\frac1{1-\zeta_k}+\sum_j h_j\zeta_k^j\right].
$$
This follows by differentiating the finite geometric sum. It cannot vanish if $\zeta_k$ has prime-power order, since $1-\zeta_k$ has nonunit norm. For the single polygons choose $k=4$ except at $M=15,21,24$ where one uses $5,7,8$ respectively. These choices have prime-power order in every case.

## A residue for two polygons

For the two 15-gons let $w=e^{2\pi i(\alpha_2-\alpha_1)}$ denote the ratio of the initial phases. Take $k=5$ so $\zeta_k$ has order three. For each polygon call the bracket above multiplied by $1-\zeta_k$ the number $B_{i,k}$. It is an algebraic integer congruent to $-1$ modulo the prime ideal generated by $1-\zeta_k$. The residue field is $\mathbb F_3$ by $\Phi_3(1)=3$. In particular both brackets are nonzero. Adding the two weighted sums gives
$$
                     w^5=-B_{1,5}/B_{2,5}.
$$
The ratio has residue $-1$ since its denominator is a unit at this prime.

\newpage

# 7. The only thirty-visit solution in the window

The preceding argument gives $w^5$ in $\mathbb Q(e^{2\pi i/3})$ with residue $-1$ at the prime above 3. Since $w$ is a root of unity, $w^5$ is a sixth root of unity. Indeed the only possible orders of roots of unity in a quadratic field are $1,2,3,4,6$ by the totient, and this field does not contain $i$. Hence $w^{30}=1$. If $w^{15}=1$ then $(w^5)^3=1$, impossible by the residue. The two 15-gons therefore interlace into a regular 30-gon.

Translate the earliest visit to 0 and label the visits by increasing phase $j/30$. With span at most $8/5$ their times are $j/30+h_j$ with $h_0=0$, $h_j\in\{0,1\}$ and $h_j=0$ for $j>18$. Set
$$
 H(X)=\sum h_j X^j,\qquad V(X)=1-(1-X)H(X).
$$
The four weighted orders require $V$ to vanish at roots of orders $15,6,30,15$ respectively. Thus $V$ is divisible by
$$
                    B(X)=\Phi_6(X)\Phi_{15}(X)\Phi_{30}(X).
$$
This has degree 18 and $B(0)=B(1)=1$. Since $V$ has degree at most 19 and also equals one at both endpoints, the quotient is identically one. Direct multiplication gives
$$
 \frac{1-B(X)}{1-X}=X+X^2+X^4+X^5+X^7+X^8+X^{11}+X^{14}+X^{17}.
$$
This is exactly the schedule stated on page one. The ordinary orders vanish on the polygon. The divisibility just proved gives the weighted zeros in the reverse direction as well. The last visit is $1+17/30$ turns after the first.

The argument has used integer lifts only where specified. In particular, it places no restriction on the order of the visits in the exclusions for fewer than thirty.

\newpage

## Checking the rank

Let $\eta=e^{2\pi i/30}$. On unlifted indices a linear combination of the thirteen real columns from Section 1 can be written as a complex exponential polynomial
$$
            f(j)=\sum_{r=-4}^4 A_r\eta^{rj}
                  +j\sum_{r\in\{-2,-1,1,2\}}B_r\eta^{rj}.
$$
If the combination vanishes at all visits, $f(j)$ vanishes at $j=16$ and $18,\ldots,29$. With the forward shift $E$, this sequence is annihilated by
$$
      \prod_{r=-4}^4(E-\eta^r)
      \prod_{r\in\{-2,-1,1,2\}}(E-\eta^r).
$$
Its degree is 13, the constant term is nonzero and the coefficient of $E$ is nonzero. Indeed its ratio to the constant term is minus the sum of the reciprocals of all thirteen roots counted with multiplicity. Each reciprocal has positive real part. Apply the recurrence starting at 16. Only $f(17)$ can contribute, so $f(17)=0$ also. Thirteen consecutive zeros force the whole sequence to vanish. The exponential polynomials displayed above are independent. For example, taking the difference $f(j+30)-f(j)$ first separates the $B_r$ by finite Fourier inversion, then the same inversion applies to the $A_r$.

The full rank and the moment tests now give exact fifth-order attainment by the proposal's sufficient condition. This proves the theorem.

## Independent arithmetic checks

The accompanying [class_check.py](class_check.py) tests the class argument on exact examples, including the failure of direct removal of the seventh powers. The script [check.py](check.py) verifies the elementary numerical inequalities with integers, checks the ordinary and weighted tests by polynomial division, and checks a rank minor by reduction modulo 31 at a primitive thirtieth root. It also tests changes to the lifts and independently enumerates all $2^{18}$ eligible lift patterns modulo 31. These calculations are optional. No enumeration of a bounded list of possible denominators is used in the proof.

The result settles the restriction to rational time differences. In particular taking larger and larger integer time grids cannot produce exact attainment with 28 visits. The proof leaves the unrestricted minimum undetermined.
