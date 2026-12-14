# When do alternating Riesz chains collapse?

<a name="the-sharp-charge-ratio-threshold-for-alternating-riesz-chains"></a>

**Yingbo Sun** ([orcarider7](https://github.com/orcarider7)) · [Preprint v0.6.0](https://github.com/orcarider7/alternating-riesz-chains/tree/v0.6.0) · 14 December 2026

How many sites must an alternating inverse-square chain contain before compression can drive its energy to $-\infty$? A cluster brings like charges and intervening unlike charges close together. Their attractive and repulsive energies grow at the same rate, so both the charge ratio and the size of the cluster matter.

**How far apart are the two thresholds?** Let the charge ratio approach $3+2\sqrt2$ from above. The first period allowing collapse divided by the first period with a negative second variation at equal spacing converges. The limit is between $3/4$ and $3\sqrt3/(2\pi)$, or about **75% to 82.7%**. The proof identifies the limit by optimizing a density on the line. [Theorem 8 and Corollary 9](finite-period-collapse.pdf#page=14) · [Proof outline](#the-long-period-limit) · [Recompute the checks](check_long_period.py)

**At every even period from six onward, local stability can coexist with collapse.** For each such period there is a range of charge ratios in which small changes of the equal gaps raise the energy, but compressing a suitably chosen block drives it to $-\infty$. One can even choose the ratio so that this is the first collapsing period. At the upper end of the coexistence range, equal spacing is a saddle. The proof uses a cubic term at six sites and a fourth-order test with a second harmonic at every longer period. [Theorem 7](finite-period-collapse.pdf#page=12) · [Nonlinear test](finite-period-collapse.pdf#page=10) · [Exact checks](check_all_periods.py)

**Which period collapses first?** As the charge ratio increases, the first collapsing period steps down through the even numbers to four. At ratio six, a finite minimum exists through period 76. Collapse first occurs at 78, while equal spacing stays strictly locally minimizing modulo translation through 94. The first negative second variation occurs at 96. At ratio $7.5$, just six sites suffice for collapse with local stability. [Period 78](collapse-onset.md) · [Six-site example](six-site-threshold.md#local-stability-and-the-cubic-test)

[Full manuscript (PDF)](finite-period-collapse.pdf) · [LaTeX source](finite-period-collapse.tex) · [Reproduce the certificates](#reproducing-the-results) · [Literature and priority](PRIOR-ART.md) · [Citation information](CITATION.cff)

**中文摘要**　把等距排列的间隙稍微调一调，能量就会上升。但把其中一段挤得足够紧，能量却可以降到负无穷。对固定长度的反平方交替粒子链，我们证明，从六点开始，每个偶数周期都有一段电荷比能让这两种现象同时出现，而且还能让它成为第一个可塌缩的周期。电荷比到达局部稳定的上界时，等距排列变成鞍点。六点用三阶项证明，八点及以上用带二次谐波修正的四阶项证明。电荷比固定为 6 时，首次塌缩发生在 78 点，直到 96 点才出现二阶变分为负的方向。新稿第 7 节证明，当电荷比从上方趋近 $3+2\sqrt2$ 时，两个首次周期的比值有极限，介于 75% 和约 82.7% 之间。临界粒子块经过缩放和平移，可以选出一列密度收敛到连续问题的最优形状。形状是否唯一、比值的精确数值是多少，仍需研究。

## Model and theorem

A cell contains an even number $N\ge2$ of particles in strict order, with $x_{i+N}=x_i+L$ for cell length $L>0$. The charges alternate between $q_{2j}=m$ and $q_{2j+1}=-1$. The pair energy is $-q_iq_j/|x_i-x_j|^p$. Like charges attract and opposite charges repel in this convention. For $p>1$, the energy per particle is the absolutely convergent sum

$$
E_p(X)=-\frac1N\sum_{i=0}^{N-1}
\sum_{\substack{j\in\mathbb Z\\j\ne i}}
\frac{q_iq_j}{|x_i-x_j|^p}.
$$

It counts each pair in both directions and includes all image cells. The mean gap is $\ell=L/N$. With $N,L$ fixed, collapse means $\inf_X E_p(X)=-\infty$ over the admissible ordered configurations. The transformation $x_i\mapsto a x_i$ for $a>0$ scales the energy by $a^{-p}$, so collapse at a given period is independent of the positive cell length. We take $m\ge1$ for the finite-period classification. Exchanging species, reversing the charge signs and rescaling the magnitudes maps a ratio $0<m<1$ to $1/m$ and changes the energy by a positive factor. [Original periodic model](https://doi.org/10.1007/s10955-020-02603-2) · [Four-site normalization](four-sites.md#energy-and-normalization)

### A finite block decides collapse

For $p=2$, write $S_n(x;m)$ for the open energy of $n$ ordered sites, with pairs counted once. In a heavy-ended block the first and last sites both have charge $m$. A periodic cell of even size $N$ collapses exactly when some heavy-ended open block of $N-1$ sites has negative $S_{N-1}$.

To see the lower bound, cut the periodic cell at its largest gap, which is at least $L/N$. The terms involving other image cells are then uniformly bounded. Orient the remaining cell from a heavy site to a light site. From the terminal light, each earlier light can be paired with a closer heavy, so removing the terminal light lowers the open energy. Nonnegative energy for every heavy-ended block of $N-1$ sites therefore bounds the periodic energy below. For the converse, compress a negative open block by a factor $\delta\downarrow0$ and keep the terminal light at a fixed positive distance. The internal block contributes $2S_{N-1}/(N\delta^2)$ to $E_2$ and all other terms stay bounded. [Detailed reduction](collapse-onset.md#1-reduction-to-an-open-chain) · [Variable-charge version](collapse-ladder.md#periodic-consequence)

## The finite-period thresholds

For $k\ge1$ let $\mu_k$ be the infimum of charge ratios $m\ge1$ at which some heavy-ended open block of $2k+1$ sites has negative energy, and set $\mu_0=+\infty$. Then

$$
8=\mu_1>\mu_2>\cdots\downarrow 3+2\sqrt2.
$$

Every such open block has positive energy for $1\le m<\mu_k$. At $m=\mu_k$, all such blocks have nonnegative energy and a finite block attains zero. Above $\mu_k$, a negative block exists. Together with the reduction, this gives the classification

$$
\text{First collapsing period }N=2k+2
\quad\Longleftrightarrow\quad
\mu_k<m\le\mu_{k-1}\qquad(k\ge1).
$$

Period two always has a finite minimum. For period $2k+2$, a finite minimum exists throughout $1\le m\le\mu_k$, including the exact threshold. For $1\le m\le3+2\sqrt2$, no finite period collapses. [Threshold theorem](collapse-ladder.md) · [Periodic attainment proof](finite-period-collapse.pdf)

For a fixed block shape, the open energy is the quadratic $mC-m^2A-B$, where $C,A,B$ are the inverse-square distance sums for mixed, heavy-heavy and light-light pairs respectively. Dividing each same-charge interval into blocks of odd index length gives a strict finite-block lower bound at $m=3+2\sqrt2$. At each critical ratio, a finite zero-energy block can be extended by a distant light and heavy whose net energy increment is negative. This lowers the next threshold strictly. To obtain a finite zero at that next threshold, normalize the smallest gap of a minimizing sequence to one. Any gap that tends to infinity would split the block into shorter clusters with a strictly positive total energy, contradicting the zero limit. Finally, uniformly spaced open blocks have negative limiting energy per site whenever $m>3+2\sqrt2$, giving the limit of the decreasing sequence. [Dyadic bound](collapse-ladder.md#charge-dependence-and-the-limiting-threshold) · [Strict decrease and attainment of open-block zeros](collapse-ladder.md#strict-decrease-and-attainment)

At a critical ratio for a period of at least six, the only way to approach a collision with bounded energy is to compress all but one site into a heavy-ended block. The lowest boundary energy places the remaining light at the antipode. Opening a zero-energy block by a small positive scale strictly lowers the periodic energy below that boundary value, so a minimum occurs in the interior. At period four the two lights bisect the arcs between the heavies, and every positive pair of arc lengths gives a minimum at the critical ratio. [Manuscript](finite-period-collapse.pdf) · [Review record](https://github.com/orcarider7/paper-replication-lab/blob/main/REVIEW.md)

### Four and six sites

- **Four sites.** For three open sites with successive gaps $a,b$, the energy is $m(a^{-2}+b^{-2})-m^2(a+b)^{-2}$. Convexity gives $(a+b)^2(a^{-2}+b^{-2})\ge8$, with equality at $a=b$. Hence $\mu_1=8$. More generally, the exact four-site threshold is $2^{p+1}$ for $p>1$. Below it the equally spaced chain is the unique ground state up to translation. At the threshold the two heavy sites may have any positive separation, and each light site bisects its arc between them. [Four-site ground states](four-sites.md)
- **Six sites.** The critical ratio $\mu_2=16(1+3u)/(9(1-u)^3)$ has certified enclosure $7.44624222875<\mu_2<7.44624223510$. Its parameter $u$ is the unique root in $(1/4,13/50)$ of

  $$
  256u^2(3+u)(1+3u)-128(1+3u)(1-u)^3+9(1-u)^6=0.
  $$

  The proof uses a stationary symmetric five-site block at the threshold and a convexity certificate valid for every five-site shape. The periodic minimum is attained for $1\le m\le\mu_2$, including at the threshold. [Algebraic threshold and global certificate](six-site-threshold.md) · [Critical case, §4.4](finite-period-collapse.pdf#page=5)

## Why the cutoff is exactly 78 at charge ratio six

Two exact computations settle the cases on either side of the cutoff.

1. **Through period 76.** An integer flow proves that the absolute same-charge contribution is at most $\rho$ times the mixed-charge contribution for every heavy-ended 75-site block, with $\rho=228876486320393532885019483/228881835937500000000000000<1$. For increasing reference coordinates $B$ and arbitrary ordered coordinates $x$, convexity of the cube bounds $(B_v-B_s)^3/(x_v-x_s)^2$ by the sum of the corresponding expressions along a path from $s$ to $v$. The flow routes same-charge terms along mixed edges. Its exact checked capacities give the strict margin. Padding with sites that recede to infinity extends the bound to shorter blocks. The margin also controls all interior adjacent gaps. The terminal-light contribution controls its adjacent gap, so the energy tends to $+\infty$ whenever any cyclic gap tends to zero. This gives attainment by compactness of the closed gap simplex. [Universal lower certificate and attainment](collapse-onset.md#2-a-certificate-valid-for-every-choice-of-the-75-positions) · [Integer flows](flow-75.json)
2. **From period 78 onward.** A 77-site block has evenly indexed sites at $g((j-38)/38)$, where $g(t)=2t+t^5$, and odd sites at the midpoints of their neighbors. Signed integer arithmetic gives $10^6 S_{77}\le -36{,}340{,}297$. Compressing this block drives the energy to $-\infty$ in every even period $N\ge78$, with the remaining sites held at distinct positive distances. [Rational upper witness](collapse-onset.md#3-a-negative-77-site-block)

The same methods give strict enclosures of width $10^{-7}$ for the four critical ratios for periods 74, 76, 78 and 80. A flow checks positivity for every open shape at the lower endpoint of each enclosure. A rational shape has negative energy at the upper endpoint. These enclosures and the strict ordering give the following certified ranges, including the endpoints shown.

- From $5.9921304$ to $5.9961805$, the first collapsing period is 80.
- From $5.9961806$ to $6.0004364$, the first collapsing period is 78.
- From $6.0004365$ to $6.0049142$, the first collapsing period is 76.

The transition between each consecutive range lies strictly within the intervening gap. [Exact endpoint data and verification](charge-windows/README.md)

## When equal spacing loses local stability

At $p=2$, for even $N\ge4$ set $u_N=(2/N)(1-2/N)$. The Hessian at equal spacing is positive semidefinite exactly when

$$
m+m^{-1}\le H_N,\qquad H_N=6+8u_N+2u_N^2.
$$

Write $m_{\mathrm H}(N)$ for the larger root of $m+1/m=H_N$. Equal spacing is strictly locally minimizing modulo translation below this root. Above it there is a direction of negative second variation. At equality, four sites have a family of global minimizers. Every even period from six onward gives a saddle. For $N=2k+2\ge6$, the interval of coexistence is exactly

$$
\mu_k<m<m_{\mathrm H}(N).
$$

The left endpoint still has a finite global minimum. At the right endpoint the Hessian is positive semidefinite but small displacements can lower the energy. To show the interval is nonempty, a construction with rational positions covers $6\le N\le42$. Removing eight sites from a larger cotangent grid gives a negative block at $m_{\mathrm H}(N)$ for every even $N\ge44$. [Proof outline](inverse-square.md#the-two-thresholds) · [Six-site endpoint](six-site-threshold.md#local-stability-and-the-cubic-test) · [Full proofs, §§6.3–6.4](finite-period-collapse.pdf#page=10)

## The long-period limit

Write $\delta(m)=m+1/m-6$. At period $N=2k+2$, the collapse threshold satisfies $N\delta(\mu_k)\to\Gamma$, while the local Hessian threshold satisfies $N(H_N-6)\to16$. The two first periods grow like $\Gamma/\delta(m)$ and $16/\delta(m)$ as $m$ decreases to $3+2\sqrt2$ from above. The bounds on their limiting ratio concern this regime only. The finite example $78/96$ follows separately from integer certificates.

For nonnegative probability densities on the line with finite numerator and finite cubic integral, the coefficient is

$$
\Gamma=\frac{12}{\pi^2}\inf_f
\frac{\displaystyle\iint_{\mathbb R^2}\frac{(f(x)-f(y))^2}{(x-y)^2}\,dx\,dy}
{\displaystyle\int_{\mathbb R}f(x)^3\,dx},
\qquad 12\le\Gamma\le\frac{24\sqrt3}{\pi}.
$$

- **Lower bound for all critical blocks.** Spread equal mass on each gap and rescale to make the cubic integral one. Completing squares for an exponential kernel bounds the fifth moment of these densities and controls the fractional energy after smoothing. This prevents very short gaps from carrying unaccounted cubic mass. [§§7.2–7.3](finite-period-collapse.pdf#page=15)
- **Matching upper bound.** Place the $N-1$ sites at successive quantiles of a smooth density. Subtract the singular part of the pair sum, average the four parity classes and then optimize the shape. The standard Gaussian alone gives the displayed upper bound. [§7.4](finite-period-collapse.pdf#page=17)
- **Shape at the threshold.** Any sequence of normalized zero-energy critical blocks has a translated subsequence whose gap densities converge in both $L^1$ and $L^3$ to a minimizer. This leaves uniqueness unsettled. The result describes static configurations. [§7.5](finite-period-collapse.pdf#page=18)

## Collapse beyond the threshold

For general $p>1$, equal spacing uniquely minimizes the energy up to translation at every positive density and every even period exactly when

$$
m+m^{-1}\le 2^{p+1}-2.
$$

If $d_i=x_{i+1}-x_i$, the exponential-kernel argument gives

$$
E_p(X)\ge\frac{C_p(m)}{N}\sum_{i=0}^{N-1}d_i^{-p},\qquad
C_p(m)=m2^{-p}\zeta(p)\big[2^{p+1}-2-(m+m^{-1})\big].
$$

The inequality is strict for unequal gaps, even when the coefficient is zero. A uniformly spaced chain with gap $d$ has energy $C_p(m)d^{-p}$. When $C_p(m)\ge0$, convexity in the gaps gives the minimum value $C_p(m)\ell^{-p}$. When $C_p(m)<0$, sufficiently long uniformly spaced open blocks have negative energy. Compressing such a block proves collapse for all sufficiently large even periods. At $p=2$ this gives the limiting charge ratio $3+2\sqrt2$ for $m\ge1$. At $m=6$, the first even period that collapses by uniform compression of the entire open cell is 162. The 77-site certificate illustrates how varying the gaps can substantially lower the first collapsing period. <a name="how-large-must-a-uniformly-compressed-block-be"></a> [All-exponent proof](all-period-riesz.md) · [Uniform compression calculation](all-period-riesz.md#how-large-must-a-uniformly-compressed-block-be)

<a name="exponential-gap-estimate-with-unequal-charges"></a>
<a name="from-exponentials-to-riesz-kernels"></a>
<a name="convex-envelope-for-positive-exponential-mixtures"></a>

For positive mixtures of exponential kernels with integrable tails, the proof also identifies the limit of the energy infima as the even period grows. It equals the lower convex envelope of the corresponding uniform-chain energy evaluated at the mean gap, allowing the value $-\infty$. [Exponential gap estimate](all-period-riesz.md#exponential-gap-estimate-with-unequal-charges) · [Passage to Riesz kernels](all-period-riesz.md#from-exponentials-to-riesz-kernels) · [Convex-envelope proof](all-period-riesz.md#convex-envelope-for-positive-exponential-mixtures)

<a name="example-and-relation-to-prior-work"></a>

Bétermin, Knüpfer and Nolte's Corollary 2.3 proves crystallization under the sufficient condition $m+m^{-1}<2^{p+1}/\zeta(p)$ for $p>p_1\approx1.465$. At $p=2$, the sharp all-period bound here includes $m=5$, which lies outside that sufficient range. The proof extends the neutral exponential gap estimate in the Codex–Jiang draft by retaining the term proportional to $(m-1)^2$. The [priority search](PRIOR-ART.md) records the dated literature and upstream comparison. It found no equivalent finite-period classification in the sources checked. Literature priority remains open. [Corollary 2.3 and its proof](https://arxiv.org/abs/1804.05743) · [Pinned Codex–Jiang draft, Theorem 3](https://github.com/xiujiang4/alternating-particle-chains/blob/a48fe4c2623a29dd45edd227410a07baba400250/en/paper.tex)

## Reproducing the results

Run these commands from the repository root with Python 3.9 or later. The verification scripts use the standard library.

```sh
python check_collapse_onset.py
python check_charge_windows.py
python check_six_site.py
python check_six_site_endpoint.py
python check_all_periods.py
python check_phase_average.py
python check_long_period.py
python check_finite_cells.py
python verify.py
```

- `check_collapse_onset.py` checks 4,078 integer flow records and the negative 77-site witness for the cutoff at 78. [Proof and verifier](collapse-onset.md#verification-and-credit)
- `check_charge_windows.py` checks both rational endpoints of all four charge enclosures using the compressed JSON data. [Endpoint data and method](charge-windows/README.md#reproducing-the-bounds)
- `check_six_site.py` verifies the rational enclosure for $\mu_2$ from the polynomial. The derivation and the proof of the universal lower bound are given separately. [Six-site proof](six-site-threshold.md)
- `check_six_site_endpoint.py` checks the negative five-site block at $m=15/2$, the Hessian margins at periods six and eight, and all 15 unordered pairs at the six-site Hessian threshold. The sign of the third derivative is certified using arithmetic in $\mathbb{Q}(\sqrt{238})$ after a positive rescaling.
- `check_all_periods.py` compares all 27 coefficients of the quartic numerator identity, evaluates the 19 small open blocks with exact fractions and checks the large-period loss bound.
- `check_phase_average.py` uses all unordered pairs of the periodic kernel at six periods, including eight. This floating-point comparison tests the formula independently of the polynomial reduction.
- [check_long_period.py](check_long_period.py) checks 48 rational instances of the exponential identity and the tent integral $9/16$. Direct sums on grids of 32 through 1,024 sites test a fixed Gaussian–Cauchy mixture. The scaled root goes from 15.488177 to 14.426712, approaching the trial prediction 14.395887. This nonoptimal trial has its own coefficient, larger than the upper bound on $\Gamma$.
- `check_finite_cells.py` checks the four-site identity, the Hessian thresholds, and the cotangent and rational collapse witnesses. `verify.py` evaluates the gap bound on examples and checks the exact cutoff for uniform compression. [Hessian and trial configurations](inverse-square.md) · [All-period calculations](all-period-riesz.md#how-large-must-a-uniformly-compressed-block-be)

The optional flow generator uses SciPy. Run `python generate_flow.py alternative.json` for the fixed-ratio reference, or `python generate_flow.py alternative.json --reference charge-windows/open-75.json.gz` for one of the variable-ratio references. The stored certificates can be verified independently of how the reference positions and flows were generated. [Flow generator](generate_flow.py)

## Credit and version history

OpenAI Codex contributed to the proofs, verification code and writing. The [technical review record](https://github.com/orcarider7/paper-replication-lab/blob/main/REVIEW.md#long-period-limit-14-december-2026) documents the AI checks. This preprint has not undergone journal peer review.

**Suggested citation**

Sun, Yingbo (2026). *Finite-period collapse thresholds for alternating inverse-square particle chains*. [Preprint, version 0.6.0](https://github.com/orcarider7/alternating-riesz-chains/blob/v0.6.0/finite-period-collapse.pdf).

[Fixed-ratio review record](collapse-onset.md#verification-and-credit) · [Variable-ratio review record](collapse-ladder.md#attribution-and-checks) · [Citation metadata](CITATION.cff)

The [six-site version](https://github.com/orcarider7/alternating-riesz-chains/tree/v0.4.0) left the longer-period endpoints open. The [all-period version](https://github.com/orcarider7/alternating-riesz-chains/tree/v0.5.0) settled those endpoints. The current [manuscript](finite-period-collapse.pdf) adds the limiting period ratio and critical density profiles. The earlier [fixed-ratio cutoff PDF](first-collapse.pdf) and [finite-threshold account PDF](finite-collapse-thresholds.pdf) record the original stages, including the algebraic six-site threshold treated in a [separate proof note](six-site-threshold.md). The [priority record](PRIOR-ART.md#search-record-and-limits) links to the dated releases and pinned source versions. [Companion replication studies](https://github.com/orcarider7/paper-replication-lab)
