# A lower bound for site percolation on the simple cubic lattice

For independent nearest-neighbour site percolation on the simple cubic lattice, the proposed enclosure is

    2811545241/10000000000 ≤ p_c ≤ 1/2.

This contribution concerns only the lower endpoint **0.2811545241**. We bound the probability of an infinite open connection by following a shortest path until a stopping rule applies. A finite computation then gives sixteen strict inequalities. Together they imply that the probability of such a connection is zero at the displayed lower endpoint. This is a proposed computer-assisted proof subject to mathematical review. The right endpoint uses [Campanino and Russo (1985)](https://doi.org/10.1214/aop/1176993004), as allowed by the [problem statement](https://lefttosolve.com/physics/p/cubic-lattice-site-percolation-threshold).

## Relation to other bounds and what the verifier checks

The [published comparison of Georgakopoulos and Panagiotis](https://doi.org/10.1017/S0963548323000214) is 0.2522. See [equation (16) of their preprint](https://arxiv.org/abs/2107.06272). For earlier shortest-path counting see [Caleb Ashton](https://kaust-a-laut.github.io/pdfs/z3-site-lower-bound-0.263376-proof.pdf). The four-step histories, deletion of the past neighbourhood, forced closures and short alternative paths build on [PR 219743](https://github.com/lefttosolve2/open-math-agents/pull/219743) (0.27825463) and [PR 252549](https://github.com/lefttosolve2/open-math-agents/pull/252549) (0.278747197). Other programs that compute their bounds inside the verification environment include [PR 240455](https://github.com/lefttosolve2/open-math-agents/pull/240455) (0.2719) and [PR 257623](https://github.com/lefttosolve2/open-math-agents/pull/257623) (0.27297996). Left to Solve board notes 2410138 and 2537841 suggested using overlapping detours. Notes 2411936 and 2413862 warned about charging a site more than once.

[Cameron-Lyons, PR 334422](https://github.com/lefttosolve2/open-math-agents/pull/334422) proposes the **higher** lower bound 0.281501787. That proposal was open at the time of writing. Its author describes two offline enumerations and provides generators, tables, short checks and exact final comparisons. That work on competing predecessors, overlaps and the change in closure probabilities with the parameter informed this approach. We have not independently reproduced its full enumerations and make no claim to a numerical record.

The contribution here is a **self-contained verification**. The only search inputs of substantial size are choices of which proved inequality to use on a prefix. All probabilities, exit tables, clause interactions and terminal sums used in the proof are generated during the run. The positive test vector can also be chosen freely. A bad choice can lose the strict inequalities. No assertion about the quality of the offline search is required.

The verifier uses the following steps.

1. Work with sixteen punctured graphs and compare their infinite-connection probabilities with positive weights. At each prefix a decision to continue can depend on the open states of certain nearby sites. Section 3 explains why this conditioning is allowed.
2. Bound short competing routes jointly. For larger detours, nested indicators give a conditional bound that also covers overlapping clauses.
3. Keep the allowed exits and, in an auxiliary computation, the neighbours already known to have failed. At selected leaves inspect three more steps. Charge each additional closure at most once, allowing for its dependence on the old clauses.
4. Scale the costs by the stopping depth and the number of forced closures. A thinning argument controls the change of parameter. The final comparisons use integers.

## Reading and reproducing the certificate

Run `python3 -I run.py` with Python 3.12. It uses only the standard library. The final JSON line contains the interval. The counters and timing output before it play no role in the proof. The temporary pause in Python's cyclic garbage collection affects only this process during the finite traversal. Reference counting and explicit cache clears remain active. The original setting is restored in a `finally` block.

The long `PACKED` string is Base85-encoded LZMA data. It expands to 220,906 bytes. Read the pairs of bits in each byte from low to high and take the first 883,624 instructions. No instruction contains a cost or executable Python. The traversal consumes them in preorder and checks that it has reached the end. Section 4 describes all four options. As cross-checks, the expected numbers of instructions of types 0 through 3 are 718, 173,766, 484,550 and 224,590. These counts are not used in the proof.

| Mathematical step | Functions in `run.py` |
|---|---|
| Prefix geometry, deletions and clauses | `full`, `filtered`, `extend`, `fresh_sites` |
| Avoidance and additional closures | `prob`, `split`, `longcredit`, `additional`, `fee`, `applyfee` |
| Restricted exits and the last three steps | `price_exits`, `after`, `level3`, `leaf`, `quote` |
| Stopping, symmetries and aggregation | `evaluate`, `tree`, `choose`, `across`, `reorder` |
| Exact endpoint comparison | `scale_costs`, `verify_interval`, `good` |

The proof and implementation were developed with OpenAI Codex. The verifier regenerates the quantities for this construction independently of the files and code of other submissions. Its correctness depends on the argument below as well as a successful run.

## 1. Sixteen probabilities

Call a path induced if its vertices are distinct and only consecutive vertices are adjacent. For an induced four-step history H = (0,h₁,…,h₄) delete the four nonzero vertices and their neighbours, except 0. Denote the deleted set by D. Let b(H) be the probability that 0 belongs to an infinite open component in this punctured lattice, including the requirement that 0 be open. The 534 histories have 16 orbits under signed coordinate permutations. Only their orbit matters for b. Choose a representative of each orbit and work throughout that row in its fixed coordinate frame.

Let v be the positive integer vector called weights and let C = max_i b(i)/v_i. We will bound each b(i) by C times a number strictly smaller than v_i. This forces C = 0. We do not have to divide by C.

In any infinite open component of 0 choose a breadth-first tree. A vertex at graph distance j takes a neighbour at distance j−1 as parent. Prefer the one with **largest** squared Euclidean norm from the origin, breaking ties by smallest lexicographic coordinates in the current frame. The tree has an infinite ray by local finiteness. Every prefix W = (w₀,…,w_k) on such a ray is induced and avoids D. Indeed any chord would shorten distance. The claim that a ray with a given prefix exists will only be used by taking necessary conditions and unions. There is no independence assumption about which ray is chosen.

For k ≥ 1 let h(W) be the orbit of the last four steps read backwards from w_k. For k < 4 complete these steps with the first 4−k steps of H starting at 0. This concatenation is induced since W after 0 avoids D. The deletions used below therefore include every hole required by this history. After leaving w_k the ray avoids all earlier prefix vertices and all their neighbours, since those have distance at most k whenever open and reachable. Delete them, except w_k, and keep D deleted. Conditional on the k+1 path sites being open, the event B of an infinite continuation from w_k in this smaller graph is increasing on untouched variables. Its probability is at most b(h(W))/p. To see this, restore all extra deleted sites as fresh independent variables except the holes required by h(W), keeping w_k open. In particular already-open earlier prefix sites are not returned for free. Before this relaxation, B uses no variable in the deleted neighbourhood.

## 2. Short competing routes

For i < j ≤ k, examine induced routes of length 2, 3, 4 or 5 from w_i to w_j whose internal sites are outside W and D. A route is forbidden to have all internal sites open if it is shorter than j−i, or has length j−i and its last internal vertex beats w_(j−1) in the parent order. Either the distance would decrease, or an available parent would be preferred. Ignoring any additional routes only weakens the test.

Write A_W for the decreasing event that every retained forbidden set has a closed site, and a_W for its probability. A singleton forces closure. Count each forced closure once. Remove any larger set containing a forced site or a smaller forbidden set. The resulting event is identical. In the program, `extend` discards earlier non-singleton sets containing the newly appended site, since it is now on the path, and adds routes ending at that site. A previously redundant superset cannot become necessary when a subset is discarded for meeting the path, because it meets the path too. All these operations are performed separately for each active history and orientation by masks. A singleton cannot be a newly appended path site. It already touches two earlier vertices, contradicting inducedness if appended. In particular a chosen marked closure remains charged exactly once even when some later constraints are dropped.

### 2.1 Longer detours

We use short clauses of size at most three and also use four-site clauses. The three-site and smaller family is evaluated jointly. The remaining four-site clauses are added one at a time. Consider one such clause $E$. Let $A$ be the event of avoiding all earlier clauses, $A_0$ the avoidance of the earlier clauses disjoint from $E$, and $H$ the family of earlier clauses meeting $E$. Conditioning on all of $E$ open leaves independent sites elsewhere. By positive association of decreasing events on those sites and $\Pr(A)\le\Pr(A_0)$,
$$
\Pr(E\text{ all open}\mid A)
\ge p^4\prod_{C\in H}(1-p^{|C\setminus E|}).
$$
Indeed, the numerator of the conditional probability is at least the displayed right side times $\Pr(A_0)$. No previous clause is contained in $E$. Distinct singleton closures have already been separated off.

Here is a sharper version covering arbitrary overlaps. Let $R\subseteq E$ be the set of open sites within $E$ and $B(R)$ the conditional probability of avoiding all earlier clauses in this configuration. For every overlapping earlier clause $C$ put $h_C=|C\cap E|$ and $u_C=1-p^{|C\setminus E|}$. Every $u_C$ is positive. Write $I_C$ for the indicator that $C\cap E$ is not contained in $R$. By positive association on the sites outside $E$,
$$
 B(E)\ \ge\ B(R)\prod_{C:I_C=1} u_C .
$$
Indeed, the extra requirements when the rest of $E$ is opened are the avoidance of the residual sets $C\setminus E$, all decreasing events. Thus
$$
 \frac{\Pr(A)}{B(E)}\le
 \mathbb E_R\prod_{C\in H}\left(1+(u_C^{-1}-1)I_C\right).
$$
All coefficients in this product are nonnegative. For any nonempty family of indicators the probability they all equal one is at most the smallest individual probability, by containment. Here $\Pr(I_C=1)=1-p^{h_C}$. We may enlarge $h_C$ to any integer $j_C$ from $h_C$ through 3. Therefore, term by term, an upper bound is obtained by replacing $I_C$ with $\mathbf1_{\{U>p^{j_C}\}}$ for a *single* common uniform random variable $U$ on $[0,1]$. These new events are nested and attain the upper intersection probabilities used in the expansion. No independence of overlapping old clauses is assumed. The calculation uses only the four exact lengths into which these thresholds divide the unit interval.

Let $A_1,A_2,A_3$ be the products of the $u_C$ in groups $j_C=1,2,3$ respectively, with an empty product one. The conditional probability of all four new sites being open is at least $p^4 L$, where
$$
 L=\frac{A_1A_2A_3}{q+pq A_1+p^2q A_1 A_2+p^3 A_1 A_2 A_3},
 \qquad q=1-p .
$$
This follows by integrating the preceding product over the four intervals and taking its reciprocal. The reciprocal is nondecreasing in every residual factor. Incorporating an extra artificial hit by multiplying some $A_j$ by a factor at most one decreases the lower bound. This argument also shows that the new estimate is at least as strong as charging all multiple hits regardless of whether their intersection with $E$ is open.

The first three byte counts in the program collect all single hits by residual sizes 1, 2 and 3. A multiple hit with residual size 2 must hit two sites, so enters group 2. A multiple hit with residual size 1 may hit two or three sites, so always use group 3. For residual size 1 the affected frames are split according to actual presence of the clause. For other residual sizes a hit in any overlapping frame may apply to all frames. This conservatively includes some additional hits. The total clause count is checked to be below 256, so the five counts stay in separate bytes. The code replaces $u_C$ by its lower approximation at scale $S=2^{46}$, then computes the displayed expression using integers. Write $L'$ for this lower approximation to $L$.

To combine the resulting costs, put $\beta=1-\lfloor S p^4/1024\rfloor/S$ and start with $m=\lfloor 1024 L'\rfloor$. Bernoulli's inequality gives $\beta^m\ge1-mp^4/1024\ge1-p^4 L'$. The program may increase $m$ only when the independently downward-rounded power in down4 is at least $1-\lfloor S p^4\rfloor L'/S$. This check suffices for $\beta^m\ge1-p^4 L'$. It stops at or before 1032. For each frame sum these exponents, possibly capping the sum at 122880. The cap increases the resulting power. In the actual price table longprice all powers of $\beta$ are rounded up. Thus the product of successive conditional avoidance probabilities has been bounded from above. Only the short clauses are passed to the joint probability evaluator. All retained clauses are used in testing mark eligibility and in pricing additional compulsory closures. Omitting a detour in the geometry filter is allowed. Each retained detour is checked geometrically.

## 3. Variables used to choose when to stop

At a prefix W of length k ≥ 1 write u = w_(k−1) and x = w_k. For a legal extension y = x+d, consider z = u+d for a perpendicular turn. It is eligible for marking only if

1. z is outside W and D and its **only** neighbour on W is u,
2. z is absent from every remaining condition of A_W, including forced sites,
3. z would beat x as parent of y.

The program may represent a mark for a direction with no possible child. Its contribution is zero and it has no effect on a decision.

Each legal child has at most one mark and distinct marked directions give distinct sites. A marked child requires its mark to be closed by the equal-length two-step competitor u,z,y. This remains a forced closure at every descendant. In fact z touches u and can never be on the later geodesic. It belongs to the deleted neighbourhood for B. The sets of marks at different levels of any one ray are disjoint, since the mark at the later level is required to have no earlier contact. At its own level the whole set of marks is independent of A_W. No assertion is made that later avoidance events are independent of earlier marks.

We give the conditional argument explicitly, since allowing a path-dependent stop without this check could give a spurious gain. At each visited prefix let F_W be an increasing event of its marks (open = 1) on which we continue the search. Stop on the complement. The rule below constructs F_W deterministically from the prefix and upper bounds. At a descendant W denote the ancestor continuation tests by F_i and the product of their adjusted probabilities by L_W. An adjusted probability is Pr(F_i | the mark of the chosen child is closed) if the chosen child at that ancestor has a mark, and Pr(F_i) otherwise. Empty products are 1.

Consider the event that some infinite tree ray has prefix W, passes all ancestor tests and stops at W. Its probability is at most

    C p^k L_W a_W v[h(W)] Pr(not F_W).                         (1)

Condition first on W open, costing p^(k+1). Condition also on the particular closed ancestor marks required by the chosen children. They are already required by A_W. On the remaining product space, A_W and the stop test are decreasing, while B and all the earlier continuation tests are increasing. Harris's inequality for opposite monotonicities bounds the intersection by the product of the two group probabilities. Within the increasing group, B uses none of the ancestor marks, and the tests use disjoint sets, giving the factor L_W. Each such mark touches a vertex strictly earlier than the current tip, so it lies in the deleted neighbourhood even when its own direction was not chosen. Within the decreasing group, the new marks do not occur in A_W. Multiplying back the cost of the fixed ancestor closures gives precisely a_W times the stop probability. Apply the bound C v[h(W)]/p to B. This proves (1).

For completeness, on one Bernoulli variable the covariance of increasing and decreasing functions is p(1−p) times the product of their differences, hence nonpositive. Condition on one coordinate and induct to get the finite product inequality. Apply it first with connection to the boundary of a large box in place of B and take the decreasing limit. This also covers the infinite product space used here.

## 4. A finite recursive certificate

A price U_W bounds the event of reaching W on an infinite tree ray that passes its ancestor tests, by C p^k L_W U_W. Here reaching W includes its endpoint being open. The recursion runs backwards, from k = 13 down to 1, with three optional steps at the leaves.

The 883624 two-bit instructions in the certificate are arbitrary proof parameters. They were selected offline by a cost estimate and stored in preorder. At depth 8 or greater the program reads one instruction per visited normalized geometric path. Mode 0 stops with the type weight alone. The compulsory earlier closures and avoidance still apply in (1), with the upper estimate $a_W\le 1$ used after accounting for the ancestor decision probabilities. Mode 1 stops with the computed avoidance bound times the exit price for directions that remain geometrically possible, taking their union over the active frames. Mode 2 starts the three extra-step calculation. Mode 3 uses the ordinary recursion and is forbidden at depth 13. At depths below 8 the program always uses the ordinary recursion. Each instruction applies to every frame for that normalized path. The recursion generates every possible next step when a continuation is needed, checks that the policy ends at the expected point and uses at most 16 steps. Neither the original cost estimate nor an external table of prices enters the certificate.

For an ordinary decision at k < 13 use an upper bound s on a_W v[h(W)]. Let U_d denote the computed price at child y in direction d, and q = 1−p. Unavailable children contribute nothing. Construct a nonnegative function of the new marks,

    G = g₀ + Σ_d g_d 1{mark d is closed},

where the sum is only over marked children. Use g₀ ≥ p Σ U_d for the unmarked children and g_d ≥ p U_d/q for each marked one. Set F_W = {G < s}. This event is increasing. Choose U_W at least E[min(s,G)].

Indeed (1) gives the stop price s Pr(not F_W). For the continuing rays, take a union bound over children and apply their inductive bounds. An unmarked child contributes p U_d Pr(F_W), and a marked child contributes

    p U_d Pr(F_W | its mark closed)
      = (p U_d / q) Pr(F_W and its mark closed).

All prices here omit the common factor C p^k L_W. Their sum for the continuing rays is at most E[G 1{F_W}]. Adding the stop bound gives the desired expected minimum. A fixed depth or a fixed choice at every vertex is unnecessary. The rule only requires the actual marks at the visited prefix. The choice of an increasing continuation event is existential in this argument. The program evaluates its upper cost by averaging over the marks without sampling a percolation configuration.

### Prices for restricted sets of exits

We need upper prices for a continuation when only a subset T of the immediate neighbours of its tip can be on the remaining ray. Every other neighbour can be deleted, because it could not occur later either. For these prices use the actual parameter t with $p\le t\le p_*$ throughout. Redefine $b_i,C$ at t whenever t varies. All event bounds below include C as a factor, even if it is zero.

Write M for the geometrically present neighbours of a tip x. Remove x and M to define the exterior. A neighbour is successful if it is open and can reach infinity through the exterior. This definition uses none of the other neighbour states. An infinite connection from x with the neighbours outside T removed occurs exactly when x is open and at least one member of T is successful. For the forward implication take the last neighbour on a simple infinite path. For disjoint T,F contained in M, consider also the event that x is open, some member of T is successful and every member of F fails. We bound its probability by C times a price.

First use F empty. An upper price for a four-step history h is the smaller of $v_h$ and $p_* \sum_{j\in T} v_{h(j)}$, where $h(j)$ is the new four-step history after stepping to neighbour j. Indeed after a successful j, restore more distant holes while retaining the four-step deletions at that neighbour. The union bound pays t for the current site and includes the open neighbour in the child probability.

Here is a recursive improvement. Keep the **entire** punctured geometry during the recursion. Condition on the exterior. The event just defined increases with the open bits of T and decreases with those of F. Raise the first probabilities to $p_*$ and lower the second to p, leaving x and the exterior at t. Average over the resulting open sets U in T and G in F. The following finite costs suffice before averaging.
$$
 D(G,\varnothing)=0,\qquad
 D(G,U)=\min_{j\in U}\{ D(G,U\setminus\{j\})+
             Z_j(G\cup(U\setminus\{j\}))\}.
$$
For each j use the exact child graph consisting of the exterior and $y=x+d_j$. For a set J of directions, $Z_j(J)$ bounds the price of success through some child neighbour outside J and failure at every present child neighbour in J. In the first term of the minimum a member of $U\setminus\{j\}$ succeeds. Otherwise j must succeed and every open neighbour in J fails. Look at a last neighbour of y on its infinite path inside the child. No successful child direction a can belong to J. In fact $y+d_a$ is adjacent to the known open $x+d_a$, so its exterior success would also give that point access to infinity through the old exterior. The factor t for open x pays for open y in the child probability. This proves each candidate sum without conditioning the exterior on a failure. The identity of the minimizing j may depend on U,G. The monotonicity used to change the two probabilities was that of the event before the cost bound.

At every cutoff one may first discard the failure requirement and then restore all additional holes except the forbidden exits, using the previous valid four-step table for T. Restoring sites earlier while failure requirements are still in force could be invalid. The code uses the minimum of this fallback and the newly averaged cost. At the top it evaluates all allowed masks with F empty. Deeper in the recursion F is the complement of the allowed directions among the actual neighbours. The array entry indexed by a pair of disjoint masks stores D, then its partial expectations. In each coordinate the open weights are $p_*$ for a potential success and p for a required failure. The absent case uses coordinate zero. All sums and ceilings are in ordinary Python integers. Four transitions and three rounds are used. Symmetries transfer the upper bounds to all concrete histories. Taking minima over supersets makes them nondecreasing in T. The computation of all these prices starts from the sixteen proposed weights.

### Extra steps and the final neighbours

At each of the three extra-step decisions, let $c(V)$ be the resulting price for the last four-step history with only the geometrically possible directions at that point. The union of these sets over a group of frames is safe and can only increase the price. It is harmless to keep some directions impossible for additional reasons.

For the last endpoint $h=z+f$ after $x,y,z,h$, the code further restricts the price. It removes neighbours of h already excluded by the earlier prefix. For another legal sibling $z+g$ with larger squared norm than h, consider direction g at h. If that sibling is open then $h+g$ would have a better parent than h, or shorter distance. It cannot be the following step and cannot occur later since it touches h. For each such g one may therefore remove g when that sibling is open. The code only uses siblings available throughout the relevant frames, absent from the clauses and singletons, and with no earlier contacts. A sibling touches z and is outside the continuation. It is distinct from the chosen corner and from all earlier measured marks and charged points. In particular any earlier charged point of that parity would have another contact with the earlier prefix. Conditional on these siblings the continuation is bounded by the increasing connection event with the specified neighbours removed. Integrating their independent bits using p in place of t is conservative by monotonicity of the table. The function after implements this average. Write $c(V)$ at the last endpoint for this averaged price. No additional step factor is needed.

### An extra forced pair in the final charge

Let d,e,f be the last three forward steps after x, so that $y=x+d,\ z=y+e,\ h=z+f$. Suppose the three axes are distinct. At some final endpoints we also price
$$
a=x+f,\qquad b=x+e+f=h-d.
$$
This is used only when b is a possible exit at h, both sites are free of prior conditions and holes in all frames to which that price applies, and b has larger squared norm than z. The program checks that a has no contact with the path before x and b has none up to x. In particular, when $x+f$ equals the predecessor of $x$, the test rejects the pair. Distinct axes alone would not ensure freshness. By distinctness of the axes, a does not touch y or z, and b does not touch y or z. Neither point belongs to the old path. They cannot be among the earlier charged sites. For a the only possible contact before h is x, and an additional closure of its parity would have to touch z. For b an earlier charge would also require a contact at or before y. No chosen mark can be either point. The available sibling marks for the final exits all touch z. The stated disjointness also follows by checking these last three steps directly.

If a and b are both open then the three-step path x,a,b,h either shortens the distance or gives a preferred parent for h. Hence when a is open, b must be closed. The marked status of a can have been used in an earlier decision to continue. It is an unchosen corner in that case. Its treatment requires care. Let T be the final exit mask and let c denote the final price after averaging over other fresh siblings. We use
$$
  (1-t)c(T)+t(1-t)c(T\setminus\{-d\}).
$$
Indeed, a is a neighbour of x, so the continuation after h avoids a. When a is closed, leave b unread and allow the ordinary price. When a is open, condition on b closed, pay that closure probability, and delete the corresponding exit. The status of b is outside all earlier tests. In these two cases apply the same Harris separation to the remaining sites. In the case with b fixed, this site does not affect the old avoidance or the other charges. The conditional price is decreasing in a since the exit prices are monotone. The probability of passing the earlier continuation tests with the chosen mandatory closures fixed is increasing in a. The one-variable opposite-monotonicity inequality therefore bounds the mean of their product by the product of their means. This recovers the original earlier continuation factors. The displayed mixture decreases with t when the two prices are held fixed, because $0\le c(T\setminus\{-d\})\le c(T)$. Thus using the upper prices at p and mixing at p remains valid on the dilation interval. Two integer divisions round up. In frames in which h is not legal the program may include this same nonnegative upper price instead of zero.

**Three additional steps.** At a prefix W of length $n$ selected for the extra-step calculation retain $A_W$ unchanged throughout the last three decisions. Mark corners as in section 3, using the current longer prefix for the unique contact test and the unchanged $A_W$ for the avoidance test. At the third step use only marks valid simultaneously in all remaining frames, with strictly larger norm for the competitor. For a first step $x\to y$, a second step $y\to z$ and a third step $z\to z+f$, such a mark is $y+f$. It has no earlier neighbour on $W$ and is excluded from all retained clauses. Backtracking is excluded. It cannot coincide with the previous step's chosen mark by parity, or a closure in the first step, since a first-step closure must also touch the older prefix. The sum of the terminal weights also takes the union of possible last directions over all remaining frames for a fixed geometric prefix. This overcounts positively and permits the same upper price for all such frames.

On the first and second additional steps we use more information. In the following description $V$ is the prefix immediately before a step, $x$ and $u$ are its tip and penultimate vertex, and $y$ is a legal next vertex. Consider off-path neighbours $s$ of $y$ outside the original holes. Require closure if $s$ touches a vertex strictly before $u$ in $V$, or if it touches $u$ and beats $x$ as parent of $y$. In the first case an open $s$ would shorten the path. In the second it would give a preferred parent or a shorter path. Do not include an already forced singleton of $A_W$ or the marked corner of this chosen direction. Write $D_y$ for the remaining sites charged by this rule. Dropping some of them is allowed.

Each of these sites touches the earlier prefix and cannot be on any valid future continuation. Sites charged by the two steps have opposite parity, hence are disjoint. They do not duplicate any chosen earlier compulsory mark. Earlier ordinary choices are already forced in $A_W$. For the additional choices the marked site for the same step is explicitly excluded, and the adjacent step has the opposite parity. A mark for a later stop test has its only contact at the new penultimate vertex. It cannot be one of the earlier charged sites because each of those also has a still earlier contact. In particular this holds for the third test, at length $n+2$. For a fixed branch we do not require disjointness from *unchosen* marks of past continuation tests. On the third step to h=z+f after x,y,z, retain a further compulsory closure at h+g only if it touches a site at or before x and does not touch y. The exclusions g=−f and g=−e, with z=y+e, remove the backward step and all possible contacts with y. Indeed the three unit steps e,f,g can add to a unit vector only by a cancellation, and f=−e has already been excluded. Such a point cannot repeat a first-step charge or chosen mark, since both touch y, and the second-step charges have opposite parity. It cannot be in the actual path since h has no earlier neighbour other than z. Only closures outside the original holes and the old singleton set throughout the relevant frames are credited.

**Cost for the additional closures.** For a fixed stopped branch let $D_*$ be the union of the retained sets $D_y$. The sites in this union are distinct as explained above. No site in $D_*$ is a forced singleton of $A_W$. We need an upper bound on the joint probability of $A_W$ and the closure of $D_*$, in the original product space before forcing later path sites to be open. Put $q=1-p$.

Fix one site $s$ of $D_*$. Let $n_j(s)$ be the number of retained clauses of size $j$ in $A_W$ that contain $s$. Define
$$
r(s)=q^{n_2(s)}(1-p^2)^{n_3(s)}(1-p^3)^{n_4(s)},\qquad
f(s)=\frac{q}{q+pr(s)}.
$$
Write $A_0$ for the avoidance of the clauses not containing $s$. With $s$ closed the conditional probability of $A_W$ is $\Pr(A_0)$. With $s$ open we must avoid, in addition, every incident clause with $s$ removed. These avoidance events and $A_0$ are all decreasing on the remaining product space. By positive association their intersection has probability at least $r(s)\Pr(A_0)$. Bayes' formula gives $\Pr(s\text{ closed}\mid A_W)\le f(s)$.

Now fix the required sites closed in any order. After fixing some of them, the product measure on the other sites must still meet precisely the clauses not yet satisfied. The same argument applies to the next site with the reduced clause list. Keeping the original incidence counts can only decrease $r$ and increase $f$. Therefore
$$
\Pr(A_W,\ D_*\text{ closed})\le a_W \prod_{s\in D_*} f(s).
$$
A clause involving more than one of these sites may enter multiple counts. This weakens the estimate. A site may not itself be charged twice. The factor always belongs to $[q,1]$. It is at most the earlier product estimate $q\prod_{E:s\in E}(1-p^{|E|})^{-1}$ by $(q+pu)(q+pv)\le q+puv$ for $0\le u,v\le 1$. The argument uses the base probability, with the retained sites fixed in each geometry for the full dilation interval.

At length $n+3$ set $H(V)=c(V)$. Denote by $d_y$ the product of the retained upper factors for one additional step. Working backwards to length $n$ use

$$
H(V)\ \ge\ \mathbb E\min\left(c(V),\ p\sum_{\rm plain} d_y H(Vy)+p\sum_{\rm marked}d_y H(Vy)\mathbf1_{\rm corner\ closed}\right),
\qquad U_W\ge a_WH(W).
$$

The test for continuing again uses strict inequality of the second argument against the cap. To justify the formula, fix each possible stopped extension separately. Condition on its open path, and on the chosen mandatory ordinary and additional marked closures. A future open path can only decrease the probability of the old decreasing avoidance and additional closure event. On the remaining independent coordinates, that event and the new stop test are decreasing. The infinite continuation and the earlier continuation tests are increasing. Separate these two groups by Harris as before. The current stop marks are independent of the old event and all prior explicit charges. The infinite continuation uses none of the earlier mark sets. The ordinary chosen marks remain included in the old avoidance probability. The additional chosen marks are disjoint from it and from the extra charges, so their closure probabilities are paid explicitly. Thus each additional marked continuation has a factor $\Pr(F_V\ \text{and corner closed})$ instead of a conditional probability. The preceding product bound separates all the extra costs along this branch. Summing backwards proves the displayed formula without an extra division by $q$. All overlaps between different branches are handled by the union bound.

At length one sum over all permitted first steps for each starting history. The result is $b_i\le C p\sum_W U_W$. If all sixteen coefficients $p\sum_W U_W/v_i$ are strictly less than one, the definition of $C$ forces $C=0$. Finally every infinite component of the origin in the full lattice has an infinite breadth-first ray. Its tail after four steps avoids all four earlier vertices and their neighbours except the new root. Each of the finitely many possible initial segments gives a translated event of probability $b_i=0$. This proves $\theta(p)=0$ in the full lattice.

## 5. Dilation

### 5.1 Comparison lemma

First consider an auxiliary recurrence using the ordinary singleton factor $q^s$. The calculation in run.py uses the stronger comparison in Section 5.2. The auxiliary recurrence only serves to explain the normalization.

Fix all geometrical choices, the stopping policy and the witness. Let $p=2303/8192$, $p\le t\le p_*=4607/16384$, $r=t/p$ and $M=16$. We compare the ideal prices, before ceilings, with the upper prices of this auxiliary recurrence evaluated at $p$. For the charges the following point is important. At $t$ bound the *entire* event of old avoidance and retained forced closures by its probability at $p$. This is valid for each fixed stopped branch by monotonicity of that decreasing event. Ordinary chosen closures are part of it and are restored into its probability when undoing the conditioning. Additional chosen marks are still paid at the actual probability $1-t$. Thus the same $a_W(p)$ and the same additional factors computed at $p$ are valid for the branchwise argument at $t$. This reasoning avoids assuming that a conditional closure factor decreases with $t$.

By backward induction, at length $k$ a valid price at $t$ is at most $r^{M-k}$ times the auxiliary price at $p$. At an additional step couple the closed indicators so that they can only decrease. The step factor increases by $r$. The stop cap can be kept fixed. At an ordinary step write $X=C_q/q$, where $C_q$ indicates a closed point. Thin each one independently with probability of retention $(1-t)/q$, producing $C'$ with mean $1-t$. Then $\mathbb E[C'/(1-t)\mid C_q]=X$. The minimum of a constant and an affine function of all these variables is concave. Conditional Jensen therefore bounds its expectation for the thinned, renormalized indicators by that for the original indicators. Apply this after bounding the child prices by the induction hypothesis and taking out the common factor $r^{M-k}$. Stop prices at $t$ are bounded by their counterparts at $p$. Upward rounding preserves all the inequalities by monotonicity in the input prices. The first step outside the recursion contributes the one remaining factor $r$.

Writing $T_i$ for eight times the summed first-step price, $P=2303$, $Q=8192$, $t=x/D$, and $D=10^{10}$, the exact tests are

$$ 8v_i P^{15}D^{16}>T_i Q^{15}x^{16}. $$

These inequalities suffice to conclude $\theta(t)=0$. With the refined prices in Section 5.2 the program searches the decimal grid from $t_0$ up to $p_*$. Only this smaller interval is used in the actual check. Failure of the next numerator in this test would have no implication for the true critical probability.

### 5.2 Implemented comparison across parameters

We keep the same geometric rules and the preceding thinning argument. The parameter $t_0=2811327895/10^{10}$ satisfies $p\le t_0\le p_*$ and the test is used only for $t_0\le t\le p_*$. Set $r_0=t_0/p$ and $q_0=1-t_0$. Consider every ordinary stopping price at level $k$ including those of modes 1 and 2. At an ordinary stopping decision define $d=k$. At the start of the three extra-step procedure define $d=k+3$. All these integers satisfy $d\le M$. Denote by $s$ the number of distinct singleton closures in the reduced avoidance at the current prefix. At each such stop the code replaces the factor $q^s$ by an upper approximation to
$$
      q_0^s\,r_0^{d-M}.
$$

To prove this refinement work with the scaled price $Z_k(t)=r^{k-M}U_k(t)$, where $r=t/p$. For a fixed branch in the last three steps, the event of old avoidance and additional forced closures separates as the $s$ old singleton closures and an event on disjoint variables. This is because all larger clauses containing a singleton were removed and no additional closure was charged for an existing singleton. In the case of ordinary ancestor marks the chosen closures are restored into the old avoidance probability as in (1). The joint probability is at most $(1-t)^s$ times the second event's probability at $p$ by monotonicity on these remaining variables. Its bound at $p$ uses the conditional costs exactly as before. In the probability recursion internal one-site constraints produced by conditioning larger clauses are still evaluated at $p$. They are not included in $s$.

At an ordinary stop the scale contributes $r^{k-M}$. In the three extra steps the previous upper argument contributes at most another $r^3$. Thus the total multiplier for a stopped price is at most $(1-t)^s r^{d-M}\le q_0^s r_0^{d-M}$. The cap that ignores avoidance altogether in mode 0 may be left unchanged. At an ordinary continuation $r^{k-M}tU_{k+1}=pZ_{k+1}$. Independent thinning and conditional Jensen for the normalized closed indicators, as proved above, therefore apply with no extra factor in the scaled recurrence. The scaled current cap is bounded by the refined cap. The coefficients are monotone in all child prices, so the upward rounding is admissible at every node. In the implemented test, $T_i$ is eight times the sum of the computed upper prices for $Z_1(t)$ over the allowed first steps. In particular $b_i(t)\le C(t)\, t r^{M-1} T_i/8$. Thus the displayed strict comparisons give the required contraction at the printed endpoint. The earlier endpoint is only a free choice of $t_0$. The program checks the contraction with the fresh prices and requires no previous proof of that number.

The table for the multiplier uses the exact integers $p=P/Q$, $t_0=X/D$ and $M=16$. Its entries are the ceilings of
$$
 S\left(\frac{D-X}{D}\right)^s
  \left(\frac{P D}{Q X}\right)^{M-d}.
$$
The program checks both $p\le t_0$ and $t_0\le t\le p_*$. These local factors depend only on the proof parameters. No path counts or stopping probabilities are supplied from elsewhere.

## 6. Enumeration and rounding

- Points use x + 64 y + 4096 z with signed digits. All required coordinates and path differences have absolute value below 32. The integer comparison is lexicographic in (z,y,x). The rank comparison first uses the squared norm. Euclidean symmetries preserve this norm, and priority stores the exact orientation-dependent tie decisions.
- Normalize an induced walk by naming axes in order of appearance and making each first use positive. The 48 signed permutations are sorted by images of the three axes. For each of 16 histories the 48 flags follow the actual paths and deletions in all these frames. Bits for paths hitting a hole are discarded. The bit mask vac is constructed by inverse images of the deleted sites.
- For a used axis the child is in the same frame. For an unused axis the code picks the first frame agreeing on the old axes and sending the normalized next positive axis to the proposed actual direction. The ordering by images makes the two completions of two axes consecutive. For one used axis there are eight completions. All represent the same actual prefix and individually give upper bounds, even if the ceiling order differs. With no marks, summing one of each pair or both completions for the last axis gives exactly one contribution per new direction. At the one-step cut there are eight frames for each physical first step. Each completion gives a valid bound for that step, so their arithmetic mean does too. This accounts for the factor eight in the final test, even when intermediate roundings differ.
- Arithmetic for the avoidance probability uses S = 2^46. The original forced sites at the current stopping prefix use the refined factor above. New forced sites that arise when conditioning an edge in the avoidance recursion cost q each. For up to three further forbidden sets, inclusion-exclusion bounds their joint avoidance from above by using upper powers of p for positive terms and lower powers for subtracted terms. Larger families split into disjoint components. Within a family, condition on a shared variable. Closing it satisfies every incident constraint. Opening it removes that variable from the constraint. Any resulting one-site sets force closures, counted only once before removing satisfied constraints. Thus every edge passed to the probability recursion still has two or three sites. All products and mixtures round up. Multiplication by the proposed price and division by S also round up. The power tables and cache are built locally.
- At the start of the three extra steps write the tip as $x$ and the penultimate site as $u$. In the code, prior consists of W and the neighbours strictly before $u$. The set blocked adds the neighbours of $u$ and allblocked also adds the neighbours of $x$. A first child $y$ must avoid blocked. A second child $z$ and a third child must avoid allblocked. Backtracking from $z$ to $y$ is excluded. By parity the third child cannot be adjacent to $y$. Every step also checks the punctures. All other legal corners are detected via their common neighbour with the penultimate site. The excluded backward direction could only produce the already open predecessor, which is not an extra charge. The program groups the frame masks by the corresponding sums, marked items and charges. The three incident counts each fit in one byte because the total clause count is checked to be below 256. The function fee computes the rational conditional upper bound with a single ceiling at scale S. Each application to a price also rounds up. Reordering the ordinary sums or the marked tuple inside the exact terminal expectation has no effect.
- In the three extra steps, quote computes an expectation of a minimum with denominator Q raised to one plus the number of marks. For up to three marks, it subtracts a rounded-down expected saving from the integer cap. With four it evaluates every possibility using slow_quote. Earlier unmarked sums use 2303/8192. A marked contribution uses 12815/32768, an upper bound on 2303/5889. The expectations of minima round up. The final strict tests do not involve floating point.
- The program uses a single Python integer as 768 unsigned 32-bit lanes. expand dilates bit i to position 32i. When masks partition the live lanes, adding their weighted encodings assigns just one price per live lane. Each returned price is bounded by the maximum proposed weight 2^18 because the stop option is always present. There are at most five extensions. The unmarked numerator is at most 5·2303·2^18 + 8191. A marked numerator is at most 12815·2^18 + 32767. A conditional average numerator is at most 8192·2^18 + 8191. These fit below 2^32. The candidate sum before comparison is below 2^21. After the 13-bit and 15-bit shifts, the respective masks keep 19 and 17 low bits per lane, excluding every bit from the next lane. minimum sets a guard bit at bit 31 before subtracting. With both inputs below 2^31 no borrow crosses a lane. The resulting comparison flags select the smaller price. Accumulation at the initial cut uses unpacked Python integers.

For the third extra-step price the condition uses an upper bound on the maximum charge count over frames, including a charge whenever an incident clause is present in any relevant frame. The three counts can each be larger than necessary, raising the upper bound. The positive weights are a proposed test vector. Their provenance does not enter the proof. Runtime and memory counters are diagnostic. To reproduce the check run `python3 -I run.py` under Python 3.12. The program uses only the standard library, no data files and no network.
