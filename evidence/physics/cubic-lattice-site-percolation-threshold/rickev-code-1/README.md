# An upper bound for cubic site percolation using a reverse transfer through the entire block and onto adjacent faces

**Proposed certificate for review.** For independent site percolation with nearest-neighbour edges on the simple cubic lattice,

$$
  1/5\le p_c\le 395819/1000000 .
$$

Write $\theta(t)$ for the probability of an infinite open cluster containing the origin at density $t$. For $t<1/5$ a union bound on simple paths of length $n$ gives $6\cdot 5^{n-1}t^{n+1}\to0$. For the other endpoint we prove $\theta(395819/1000000)>0$. We use $p_c\le 1/2$ from [Campanino and Russo (1985)](https://doi.org/10.1214/aop/1176993004), which in fact proves strict inequality. This gives $\theta(32834/65536)>0$. Every subsequent implication is checked here.

**Origins.** We use the idea of reclassifying only some of the unused neighbours [rongou, PR 295028](https://github.com/lefttosolve2/open-math-agents/pull/295028), the comparison with exterior connections [treybeathard-jpg, PR 303134](https://github.com/lefttosolve2/open-math-agents/pull/303134), and especially the directed 4 by 4 layers and tensor-train labels of [qadmium, PR 334010](https://github.com/lefttosolve2/open-math-agents/pull/334010), revision b3d3ce23d695255338712659b9fc9d0973b67b51. The first three witness tables d, c, b are adapted from that revision and rounded to dyadic numbers. We introduce a separate decision for each entrance and side when only first-layer corners are reached or, on an upper-case gate, a single middle position is reached, use the full entrance value for all accepted first-layer-only contacts, allow the reading direction to change at edge entrances, make short backward connections in a partially read layer, upgrade individual exits using independent calculations of their marginal expectations, use complete backward side responses, weight side improvements jointly with the closed probability on the opposite face, control the cost of accepting a newly reached opposite trace, use a signed reverse transfer for unrestricted four-layer connectivity and a perpendicular sweep for the four sides, weight opposite upgrades by the physical occupation of a target side, fit new witnesses f and the upper-case tables and give a different layer summation and arithmetic proof. Computations were developed with OpenAI Codex. Witness generation has no role in the validity of the proof. All constants, including those from previous work, are checked by the program.

## Comparison

Consider a step from $q$ to $p<q$. Partition the lattice into $4z+\{0,1,2,3\}^3$. Call a block processed if it has been read, a frontier block if it is waiting with an offer to enter, and fresh otherwise. Every frontier block has a nonempty mask $I$ on one face, consisting of sites next to sites already connected by open paths to the seed. It also has a label $l$ in $[0,A(I)]$, where $A$ is a table invariant under the symmetries of a square, $A(\emptyset)=0$, $A(\text{full})>0$ and $0\le A<1$. No sites have been read in a fresh or frontier block.

Condition on the seed block at zero being completely open, mark it processed, offer full masks of label $A(\text{full})$ to its six neighbours, and leave all other blocks fresh. Choose one waiting block by a deterministic rule, read it at density $p$, and mark it processed. In a coordinate system in which $I$ is the least integer mask among its eight images, read four layers starting at the entrance. Break orientation ties deterministically. Set $R_0=I$. At stage $h$, $R_h$ is the union of the connected components of open sites within layer $h$ that meet the copy of $R_{h-1}$. These sites are connected to the seed by induction, including when $I$ contains several sites. The procedure can ignore any other open sites.

There are five directions of exit other than the entrance. The opposite exit trace is $R_4$ and each side trace $O=(r_1,r_2,r_3,r_4)$ consists of the four rows along that side of $R_1,\ldots,R_4$. Each trace describes contact sites on the corresponding neighbour. Only a **fresh** neighbour at an accepted exit gets a new offer. Other blocks keep their status and label.

* The opposite exit is accepted exactly when nonempty and has label $A(R_4)$.
* If $r_2=r_3=r_4=0$, a side is accepted when $r_1$ contains a middle position (on every upper-case gate, also require at least two positions in this alternative) or when $r_1$ is nonempty and the corresponding bit in the entrance's policy is one. The label is then $A(O)$.
* Otherwise a side is accepted with label
$$
 a(O)=1-\sigma-Z_1(r_1) Z_2(r_2) Z_3(r_3) Z_4(r_4).
$$
The dimensions are $1,d,d,d,1$ along this product. Integer arithmetic checks $0\le a(O)\le A(O)$ on every such mask. The four-core product is invariant under reversal of the positions in all rows simultaneously, as checked below. The receiving block can orient its entrance anew because $A$ has full square symmetry.

### A return from layer two to layer one

For upper-case gates there is an extra operation before the offers are made. It does not change $R_1,\ldots,R_4$ used by the forward exploration. For a side with first row empty, consider the two middle sites of this row in the first layer. Use them only when neither belongs to the input mask and neither has an inward neighbour in $R_1$. Call the two sites the pair. Look at the middle positions reached on that side in the second layer. If at least one is reached, read the pair and add to the first side row the open sites connected along the pair to any such second-layer contact by an open path. An open site lying below a contact is reached directly, the other may also be reached via the first. Nearest-neighbour paths used by this rule really exist. The exit label can use the augmented trace even when the new label is smaller.

Here is the conditional independence argument. In the first layer the event of exact reached set $R$ states that every site of $R$ is open, each of its components meets the input, all its outside neighbours are closed and all input sites outside $R$ are closed. For an admissible $R$ these are the only requirements. In particular all sites outside the input and the closed neighbourhood of $R$ keep their independent Bernoulli laws. Since the side row is empty, the two middle sites have no reached neighbours along the row. The additional tests ensure that they are in this untouched set. All four pairs are disjoint, since they omit corners. Conditional on $R_1$ and the input, the three later forward layers depend only on independent subsequent layers. Hence even given the full forward history these eligible pairs are still independent and product distributed. The tests and contacts are taken in the actual reading coordinates, also if axes are exchanged.

### Changing the reading axis

Most entrances lie in just one face. Some lie on an edge, in which case their canonical masks in increasing order are exactly $1,2,3,5,6,7,9,11,15$. They lie on $y=z=0$, with $z$ normally the layer direction. In addition to the ordinary reading, for each such mask choose with a prescribed probability $t_I\in[0,1]$ to exchange $y$ and $z$. This decision is independent of every site. Every position in the entrance is fixed by the exchange, so it remains a valid set of seeds even though the direction of propagation has changed.

Use the same layer and offer rules in the new coordinates. The former entrance face $z=0$ now corresponds to the side $y=0$ of that computation. Its offers are irrelevant because its neighbour is processed. Reject the physical exit $y=0$, which is now at the initial layer of the reading, regardless of which sites there have been reached. This leaves a fresh neighbour available to the auxiliary experiment with probability $q$. All other contacts used are still genuine and have the required label bounds. For mask 1 we additionally exchange $x,y$ with probability $1/2$ before this choice. This reflection leaves the physical entrance fixed. When $t_1=0$ the additional reflection is unnecessary and is skipped for a table with all nine probabilities zero.

We compare the **mixture** of these readings for every context in the original physical coordinates. In the proof of (1) the new choices are made independently after conditioning on the previous exploration. They need no compatibility with orientations used on earlier or later blocks. Randomising the exploration does not alter the independent percolation law. Positive probability of an infinite exploration in the product experiment implies positive probability of an infinite open cluster under the site marginal.

### Stronger offers for the later tables

On each upper-case gate apply the following rules in the reading coordinates. They may inspect more sites inside the current block. The joint calculation above gives the original offers. The changes below are valued separately. The table names with the additional perpendicular sweep are listed in `SIDE`.

* At each accepted side with a late trace (some nonzero row among two, three and four), let $O$ denote its original trace including the short return when applicable. Put $t_4=r_4$. For $h=3,2,1$, take $t_h$ to consist of $r_h$ together with the side row of every open component of layer $h$ meeting a copy of $t_{h+1}$ on that side. The $r_h$ here are the original forward rows. The added sites are reached through actual open paths from above, by backward induction. Use the higher label of $a(O)$ and $A(t_1,t_2,t_3,t_4)$, keeping its corresponding mask. No change is made to sides without a late trace. Having a late trace is equivalent to at least one of $t_2,t_3,t_4$ being nonzero, since the maps send empty later input to the original row.
* Starting with the same input, calculate the opposite trace $Z'$ from unrestricted connections through **all four layers** at once. Let $Z$ be the original opposite trace. We have $Z\subseteq Z'$ because all the original forward paths are allowed. Every new site has a genuine connection to the seed. If $Z$ is nonempty, use the offer with the higher label of the two, keeping the corresponding mask. When $Z$ is empty and $Z'$ is nonempty, offer $A(Z')$ even if it is less than $q$. Its possible cost will be included below. If both are empty, keep the rejection.
* In a reading with exchanged axes, the initially rejected physical exit on the first layer can take the offer $R_1$ if $A(R_1)>q$. This mask lies on precisely that face. The former entrance is still ignored.

All calculations use the same physical configuration. The dependence between these changes can be arbitrary.

### Unrestricted side contacts on the last gates

On gates in `SIDE` strengthen each of the four side offers once more, still **before** the opposite and after the backward rule on that side. Keep the same policy bit $b$ for this side. For a side mask $D$ write $L_1(D)=1$ when it is nonempty, and $L_0(D)=1$ when it contains a position other than the two first-row corners. The latter indicator additionally vanishes on the two one-site masks consisting of a single first-row middle position. In particular it is still increasing under inclusion and still equals one on every trace with a later hit. Otherwise the respective indicator is zero. On the original trace $O$, including any bridge from the second layer, the acceptance indicator is precisely $L_b(O)$. The backward rule never changes this indicator.

Let $F$ be the set of contacts reached on this side by arbitrary open paths in the whole block. This contains all the previously used sites, so $L_b(F)\ge L_b(O)$. For an already accepted side use the best available label, now including $A(F)$ as a choice, and keep the corresponding genuine mask. On a previously rejected side take the offer on $F$ only if $L_b(F)=1$ and $A(F)>q$. Otherwise retain the rejection. As before, offers through the processed face are ignored.

Let $a$ be the original label on an accepted trace, with arbitrary value on a rejection. Then
$$
 L_b(F)(A(F)-q)-L_b(O)(a-q)
$$
is a lower bound on the increase in **both** the active and the nonclosed probabilities. For an original acceptance it is a difference of offered labels. For a rejection retained on an eligible trace the expression is nonpositive. For a new offer it is the excess over the former nonclosed probability $q$. The actual improvement still dominates the earlier positive backward improvement on each side. Thus the positive part of the mean of this new expression is valid for the ordinary term. The weighted term with $h(Z)$ uses the previously established backward improvement only. These estimates apply to two different summands of the lower bound for the probability of closure of all the other targets. No addition of two unweighted improvements is made.

### Paying for the upgrades using one-exit expectations

Let $\eta=1-\max(q,\max_I A(I))$. Given all physical sites in the current block, each auxiliary exit is closed with probability at least $\eta$ both before and after each upgrade. Except for the special opposite rule when $Z$ is empty and $Z'$ is nonempty, every change stochastically increases that exit in the order closed, available, active. In particular switching a rejection to an offer of label $a>q$ increases both the active probability and the nonclosed probability by at least $a-q$. For a side the increment in each probability is at least
$$
 \mathbf{1}_{O\ge16}\max\{0,A(t_1,t_2,t_3,t_4)-a(O)\}
$$
in the integer numbering with row one least significant. For the original opposite exit put $g(0)=q$ and $g(J)=A(J)$ for $J\ne0$. For a monotone gain we may take the positive part after averaging for a weaker bound.

Telescope the changes in the five conditional exit laws, one at a time. For a monotone change in the success test below, fix $i\in S$. When the other $|S|-1$ targets are closed, hold every other exit fixed. Success is false for closed $i$ (no target in the graph) and true for active $i$ (itself a target). Depending on the value for available $i$, the increase in conditional success is the increase in either the active probability or the nonclosed probability. The argument still applies if paths outside $S$ can lead to additional sources. In all other situations the change is nonnegative by monotonicity. Conditional independence here is only that of the auxiliary choices after the entire block has been specified. Hence we may add to the original success probability
$$
 \eta^{|S|-1}\sum_{i\in S} D_i(I).
$$
Here $D_i(I)$ is any lower bound for the mean guaranteed increment for exit $i$ at input $I$. Compute these expectations in the reading coordinates. Under exchange of axes they are reordered as (bottom, first layer, right, opposite, left). The optional reflection and the mixture use the same weights as for the original reading. This gives bounds in physical coordinates. The test (1) below uses the sum of the original probability and the guaranteed improvement.

### An extra term when the opposite exit is a target

Fix the reading direction and the entire physical block. In the telescoping comparison, improve each side first, then the opposite and finally the initially rejected face if the axes were exchanged. In reading coordinates let $o$ be the opposite exit, and $g$ as above. Its original closed probability is $1-g(Z)$, including $1-q$ at an empty opposite trace. Put
$$
 h(Z)=1-g(Z)-\eta\ge0.
$$
For each side $i$ let $J_i=\mathbf1_{O\ge16}(A(t_1,t_2,t_3,t_4)-a(O))$. Its actual improvement is at least $(J_i)_+$. Conditional on the physical block, if both $i$ and $o$ are targets, the probability of closure of all the other targets at this step is at least
$$
 \eta^{|S|-2}(\eta+h(Z)).
$$
The opposite has not been improved yet. The side currently being changed is distinct from it. We may therefore **add** to the earlier estimate the term
$$
 \mathbf1_{o\in S}\eta^{|S|-2}\sum_{\text{side }i\in S}\max(0,\mathbb E[h(Z)J_i]).
$$
Use zero when fewer than two targets are present. Indeed $h\ge0$, so one can take these positive parts after averaging, separately from the earlier estimate. Do not assume independence of the side trace and $Z$.

Compute the two side expectations again, with each indicator for the last row in layer 4 multiplied by $h(Z)$ before averaging. Linearity gives exactly the weighted expectations because the input to this first transfer is the entire reached mask $Z$. Rotation of the input is allowed since $h$ has all square symmetries. Mix the corrections in physical coordinates. For the unrotated reading the opposite index is 0. For the exchanged reading the opposite is index 3, or 2 after reflection at the single-corner entrance. In the latter two terms the entrance face is discarded, and the initially rejected first layer is not a side for this estimate. In particular these three terms keep the indicator of their **own** opposite and mix only with the prescribed probabilities. The program uses this strengthening on all upper-case gates.

### An exception for a newly reached opposite face

On upper-case gates, keep the same rule for a nonempty $Z$, but whenever $Z$ is empty and $Z'$ is nonempty, **always** make the offer $A(Z')$ on the opposite face. This changes the opposite term in the estimate. The side bounds including the weighted term are unchanged since the sides are upgraded first. The last first-layer improvement after a change of axis is still monotone. All the closed probability bounds are still valid.

Condition on the reading axis and all sites in the block. Let $i$ be the physical index of the opposite face. For fixed states of the other exits let $B$ and $D$ be the changes in the indicator of success when changing $i$ from closed to available and from closed to active respectively. Average both numbers over the current independent auxiliary laws of the other four exits. We have
$$
 0\le B\le D\le1,\qquad
 D\ge d_i=\mathbf1_{i\in S}\eta^{|S|-1}.
$$
The second bound again uses simultaneous closure of the other targets. Put $A(0)=0$ for the next calculation. Write $\delta$ for the increase in activation probability and $L=\mathbf1_{Z=\varnothing,\ Z'\ne\varnothing}$. Then
$$
 \delta\ge (A(Z')-A(Z))_+,\qquad \delta\ge(4/25)L.
$$
Indeed the program checks $4/25\le A(I)\le21/25$ for all nonempty inputs and $q\le 2/5$. The change in the conditional success probability is **exactly** $D\delta-qBL$. In particular the loss of availability has a cost also when the opposite is not a target.

Every other exit has a law in the triangle with vertices $(1,0,0),(15,10,0)/25,(4,0,21)/25$ in the order closed, available, active. This follows from the checks on $q$ and the label bounds, including the comparison of the tensor labels with $A$. Maximise
$$
 c_i=\max\{0,\ (4/25)d_i+\max((10/25)B-(4/25)D)\}
$$
over the $3^4$ vertex combinations. The expression is affine separately in each law, so this bounds the expression everywhere on the product of the triangles. Since $D-d_i\ge0$, it follows that
$$
 D\delta-qBL\ge d_i\delta-c_i L.
$$
Use the positive part of $\mathbb E[A(Z')-A(Z)]$ as a lower bound for $\mathbb E\delta$ and an **upper** bound for $\mathbb E L$. The latter expectation equals $\Pr(Z=\varnothing)-\Pr(Z'=\varnothing)$ by the inclusion of traces. Thus the two differences are $(V_4-T^4)A$ and $(T^4-V_4)\mathbf1_{\varnothing}$ in the notation below. Only the opposite activation uses $A(0)=0$ here. The original side weighting still uses $g(0)=q$. Mix all five costs with the corresponding physical opposite index, just as for the activation increments. This argument also applies with a smaller nonnegative $d_i$ used consistently in the activation and penalty estimates.

### A second weighting for two targets

For the gates in `TINT` consider a context with precisely two targets in reading coordinates, the opposite exit $o$ and a side $j$ (excluding any omitted exit). Require that changing $o$ from closed to available has zero effect for **every** assignment on the other four exits, tested by all 81 comparisons. Thus $B=0$ at the opposite update.

Let $Y_j$ be the entire open set on side $j$. For any mask $C$ put
$$
 w(C)=\frac{9}{16}\left(\frac{10}{11}\right)^{|C|}.
$$
The program checks $1-A(C)\ge w(C)$ for every mask. Also $1-q\ge 3/5$. Every offer on this side uses a subset of $Y_j$, and every offered label is bounded by the value for its associated subset. Thus its conditional probability of being closed, even after its upgrades, is at least $w(Y_j)$. This uses the monotonicity of $w$ in the decreasing direction. No ordering of the numerical caps under inclusion is required.

At the opposite update $D$ is at least this conditional probability. Indeed a closed $j$ prevents success without $o$, whereas an active $o$ ensures it. The gain is at least
$$
 \mathbb E_p[w(Y_j)(A(Z')-A(Z))].
$$
Take the better of this bound and the previously credited active contribution $\eta(\mathbb E_p[A(Z')-A(Z)])_+$, leaving any conservative subtraction for the passive loss in place. In the program we add the positive excess over the actual active contribution used there. This is separate from the weighting of the earlier side upgrades with the original opposite closure probability. Each weighting belongs to a different step of the telescoping comparison. Mix over the orientations afterwards, mapping both targets back to the original coordinates.

Rotate so that $j$ is the row with bit mask 15. Use both the directed and unrestricted transfer for $A$, now with weight $10p/11$ for an open site on that side and unchanged closed weights $1-p$. These are subprobabilities, with no division by the total mass. Their difference times $9/16$ gives the displayed expression. There is no constant correction because $A(0)=0$.

### A passive opposite that cannot help

On gates in `PURE`, use the same test for two targets and zero effect of making $o$ available rather than closed. At the **earlier side update** of $j$, the change in success from closed $j$ to active $j$ is then at least the probability that the opposite is **not active**. Indeed with $j$ closed and $o$ inactive the event fails, even if $o$ is available, by the zero-effect test. With $j$ active it succeeds. This improves the previously used lower bound by exactly $q\,\mathbf1_{\{Z=0\}}$ before any opposite updates.

The late upgrade on a previously accepted side increases its active and nonclosed probabilities by at least the positive part of
$$
 J=\mathbf1_{\mathrm{late}}\big[A(t_1,t_2,t_3,t_4)-a(O)\big].
$$
The subsequent unrestricted rule retains the higher offer. Thus one may add the positive part of $\mathbb E[q\,\mathbf1_{\{Z=0\}} J]$ to the previous lower estimate. This additional term is computed by the same two side passes with the terminal weight $q\,\mathbf1_{\{Z=0\}}$, with its own deduction of $2^{-25}$ for their difference. The dyadic terminal weight is between zero and one and the previous error estimates apply directly. The increment shares a column with the other two-target correction since both have exactly the same eligibility condition and orientation. The extra addition is included in the rounding allowance.

### Two adjacent side targets

On a gate with the additional adjacent-pair test, consider the side update of $i\in S$, with $k=|S|-1\ge1$. Write $\Delta_i$ for the smaller of the improvements in its active and nonclosed probabilities. We have $\Delta_i\ge(J_i)_+$ and the ordinary credit $D_i\le\mathbb E\Delta_i$, including the rounding deductions. These statements hold before mixing orientations. Let $c_j$ be the conditional probability of closure of each of the other targets at this instant. Then
$$
 \prod_{j\ne i,\,j\in S} c_j\ \ge\
 \eta^k+\eta^{k-1}\sum_{j\ne i,\,j\in S}(c_j-\eta).
$$
All higher terms in the expansion are nonnegative. The earlier opposite correction uses only the summand with $j=o$. Any additional credit involving a passive opposite uses the case with that exit available, disjoint from this product of closures.

Take $C=13/32$, $v=5/6$, $d=3/128$. Check $\eta\ge 2d$ and $1-\max(q,A(D))\ge\eta-d+C v^{|D|}$ on every mask. For any side $j$ adjacent to $i$ let $Y_j$ be the set of its physically open sites. Its actual offer, before or after update, uses a subset of $Y_j$, or the side is rejected. Hence $c_j-\eta\ge C v^{|Y_j|}-d$. Use this for any subset of the adjacent side targets, at most two of them. For the other side targets discard the nonnegative excess. If the chosen subset has size $a$, the coefficient $\eta-a d$ left for $\mathbb E\Delta_i$ is nonnegative, so we may use $D_i$ there. In the positive weighted terms use $J_i\le\Delta_i$. Taking the best subset shows we may add, for every ordered adjacent pair in $S$,
$$
  \eta^{k-1}\max(0,C\mathbb E[v^{|Y_j|}J_i]-d D_i).
$$
The subtraction uses exactly the credit previously used in the ordinary term. This argument works even if that credit underestimates the true gain.

Compute the weighted expectation by sending $i$ to the top and $j$ to the right by a square symmetry. Multiply each layer probability by $v$ for each open site in the right column, counting even unreached open sites. This unnormalised measure still factors across sites. The bridge calculation for the top uses the two middle positions, disjoint from that column, so the conditional bridge probabilities are unchanged. Both the return transfer and the initial late offer use the modified measure. The signed difference therefore includes correlations of the two faces exactly. Sum the two orders for each pair and then mix over the reading orientations. Drop the processed face. The ten resulting columns are used only when both of their indices are targets and are multiplied by $\eta^{|S|-2}$.

The extra layer multiplier has relative error at most $u$ on conversion of the rational to binary64 and the additional multiplication contributes at most another $u$. Its exact magnitude is at most one. All positive absolute-sum bounds still apply. The extra layer errors propagate through at most four layers with norm at most one, with a combined effect below $2^{-38}$ per side expectation including the two combinations of rows. This and the original errors for the two backward calculations, the multiplication by $C$ and the subtraction of $d D_i$ are covered by the additional $2^{-25}$ deduction before taking the positive part. The ordinary final allowance includes both orders of each pair.

### More than two targets

For any gate with the additional adjacent-pair test, the two corrections concerning a passive opposite and the second weighting can also be used when $k=|S|-1\ge2$. As before require $o\in S$ and that opening $o$ as available instead of closed has zero effect in **every** assignment. The adjacent-pair terms always use the closure probabilities of side targets. For the other two corrections use the following common factor for each eligible side target $j$,
$$
                    \eta^{k-1}/k .
$$
Here the denominator counts all other targets, even if a particular one cannot earn a credit in the current orientation.

At the opposite update fix one such $j$. Requiring every other target except $o$ and $j$ to be closed has conditional probability at least $\eta^{k-1}$. Conditional independence is only for the auxiliary choices given the block. The ordinary active credit for the opposite is $\eta^k D_o$. The alternative using $j$ is at least $\eta^{k-1}\mathbb E[w(Y_j)(A(Z')-A(Z))]$. Thus one can keep the better alternative for this $j$. Average these complete valid lower bounds over the $k$ targets other than $o$, keeping the ordinary bound when a target is ineligible. This gives the stated factor for the positive excess over $\eta D_o$. It avoids subtracting a lower estimate for $D_o$ more than once in the overall calculation.

At the earlier side update of $j$, the chance of closure of all the other targets can be strengthened by treating a passive $o$ as closed for the success test, using the zero-effect condition. Require every target except $o,j$ to be closed in this additional term, giving the factor $\eta^{k-1}$ for the extra $q\mathbf1_{\{Z=0\}}$ credit. This is disjoint from the previous requirement that $o$ actually be closed. We conservatively divide this improvement by $k$ as well, so the two contributions can still use the same columns. The one additional division by an integer between one and four lies within the stated final rounding allowance.

### Weighting a perpendicular face by the final layer

Use this additional test on the gates in `ROOF` only for $S=\{o,j\}$ with one side $j$ and the opposite $o$. Let $Y_4$ be the entire open set in the fourth layer. At the side update $c=1-g(Z)$ is the probability that $o$ is closed. Put $w=(9/16)(10/11)^{|Y_4|}$. We have $0\le w\le c$ by the already checked inequalities since $Z\subseteq Y_4$, and $1-q\ge 3/5$.

Use $\Delta$ for the smaller of the increases in the active and nonclosed probabilities at $j$. For any side mask $D$ write $f_b(D)=L_b(D)(A(D)-q)$. The actual increment $\Delta$ is nonnegative, at least the signed late gain $J$ and at least $K=f_b(F)-L_b(O)(a(O)-q)$. Therefore, pointwise,
$$
 c\Delta\ \ge\ (c-w)J+wK
             = cJ+w(f_b(F)-f_b(t)).
$$
Indeed when there is a later contact $L_b(t)=1$ and the two terms containing $a(O)$ cancel. Otherwise there is no return from a later contacted side row, $t=O$ and $J=0$.

Compute $\mathbb E[cJ]$ by the signed pair of backward passes with last weight $1-g(Z)$. For the other two terms multiply the physical open weight at each of the 16 positions of the fourth layer by $10/11$, retaining the original closed weights. A factor $9/16$ remains outside. Apply the perpendicular sweep with this modification for $f_b(F)$. In the initial side plane this means its last four positions, and in later insertions exactly the sites with fourth-layer coordinate 3 in zero-based indexing. For $f_b(t)$ use the backward passes with just the last transfer modified and the terminal late value $A(t)-q$. For early traces propagate the indicator of an empty side row for layers 4, 3 and 2, multiplying by $f_b$ of the first row before the final layer-1 average. Both choices of the policy bit are evaluated. There is no renormalization.

Keep the better of this signed expectation and the sum of the earlier $\eta D_j$ and weighted side credit. In the program this means adding only the positive excess over that **same** sum, before mixing orientations. The credit for a passive opposite, when eligible, concerns a disjoint situation and remains valid. No adjacent-side pair occurs among two targets here. Fifteen columns suffice for the three possible positions of the opposite and the side indicators.

The altered perpendicular and backward passes use only weights with no larger total mass. The initial factor on the side plane adds two roundings per term as in the other weighted sweeps. The new open weights at inserted sites are rounded directly from rational values. The absolute error of the altered perpendicular expectation is again below $10^{-8}$. The terminal subtraction of $q$ is dyadic, and $|A-q|\le1$. The three successive no-contact tests for the early part and their final transfer have error below $2^{-37}$ by the same positive operator bounds. The late expectation and the two evaluations for $\mathbb E[cJ]$ use the same bounds as before, including the additional multiplication of each last-plane weight by a rounded rational factor in $[0,1]$. The combined deduction of $2^{-24}$ before taking the positive excess covers these errors and final ordinary operations. In the subtraction of the previous credits use their actual computed values, with errors of mixing included in the final bound.

### Perpendicular recovery on two adjoining sides

For gates in `EDGE`, for each ordered pair of adjacent targets use the better of
$$
 \mathbb E[v^{|Y_j|}J_i],
 \quad
 \mathbb E[v^{|Y_j|}K_i]
 =\mathbb E[v^{|Y_j|}J_i]
   +\mathbb E[v^{|Y_j|}(f_b(F_i)-f_b(t_i))].
$$
The equality holds for the very same policy bit $b$ as on the unweighted face, by cancellation as in the final-layer test. Each term in the maximum is a lower bound for the weighted expectation of the same $\Delta_i$. Either can therefore be used in the adjacent-pair inequality. No choice is made in the physical block process. In particular there is no new credit on top of two different bounds for the same term.

The second difference requires the two early policies only. Use the previous perpendicular and backward procedures, multiplying the open weight by $5/6$ in the right column at **every** depth. In the initial side plane this is the mask `0x8888`, and in the subsequent insertions the last position of each four-site row. The open weights modified in this way have total mass at most one together with the unmodified closed weights. The bridge calculation at the top still uses two sites outside the tilted column. As in the final-layer test the modified perpendicular expectation has absolute error below $10^{-8}$ and the other absolute errors are bounded as before. Deduct $2^{-25}$ for the first option and $2^{-23}$ for the second before the maximum. Deduct another $2^{-25}$ in the adjacent-pair term. All previous rules for orientation mixing and final rounding remain unchanged.

### Order of the side changes

In `FIRST` make a second computation on an ordered adjacent pair $i,j$ of targets before orientation mixing. All the corrections at side $i$ concern a fixed offer based on physical sites. Its final law is independent of the order of the four side changes. Average the valid telescoping bounds over the orders. In half of them $j$ still uses the original trace when changing $i$.

Let $s_h$ count the sites reached in the **forward** row on $j$ in layer $h$. Put $m=\sum_{h=1}^4s_h+2\mathbf1_E$, where $E$ says that the second forward row has a middle bit. The mask originally offered on $j$ has at most $m$ sites. The short return can add at most two and requires $E$. Hence for those orders the adjacent estimate with $C=13/32$, $d=3/128$, $v=5/6$ also holds using $C\mathbb E[v^mJ_i]-dD_i$ in place of its previous value. Keep the larger estimate there. In the average this adds half the positive excess over the previously computed nonnegative adjacent credit. This is valid for each ordered pair separately by linearity, since at most two adjacent sides use any of the deductions $d$.

The extra contribution uses only the forward reached rows on $j$. For any layer with open mask $Y$ the multiplier belongs to the payoff on its *particular* union $X$ of reached components. Place it before the differences over unions of components. Use $v^{s_h}$ at layers 1, 3 and 4 and $v^{s_2+2\mathbf1_E}$ at layer 2, both in the backward return and the original late offer calculations. The short-return points used on $i$ remain fresh under this weighting. Indeed on a triggering configuration they can change neither the forward row nor any later forward set. These are positive subprobability operators, including on all the augmented row spaces. Their dyadic error analysis is unchanged with the same two rounding operations per factor as for $v^{|Y_j|}$. Deduct $2^{-24}$ from the additional option before comparison. The subtraction uses the identical computed $D_i$.

Extend the final-layer test of `ROOF` to $k\ge2$ by taking **three quarters** of its positive excess, times the usual $\eta^{k-1}$. For a side with the opposite among the targets write $c=1-g(Z)$. Check $\eta\ge3/16$. If $a\le2$ adjacent deductions are being used, $4ad\le\eta$. The signed weighted side credit $W\ge0$ already present satisfies $W\le\mathbb E[(c-\eta)\Delta_i]$. If $H$ is the signed final-layer lower bound on $\mathbb E[c\Delta_i]$, then
$$
 \mathbb E[(c-ad)\Delta_i]\ \ge\
 (1/4)((\eta-4ad)D_i+W)
 +(3/4)\max\{\eta D_i+W,H\}.
$$
Thus the claimed part of the excess is compatible with every adjacent choice and the coefficient $-ad D_i$ remains exactly the same. The separate passive bonus is supported on another event. For $k=1$ the original full excess is retained.

### Shared insertion maps

For the unweighted and weighted side evaluations, generate up to four arrays in one pass. Each uses its own exact parameter $p$, its corresponding $q$, its own terminal function and its own weighting rule. Only the integer maps between successive partitions are shared. Take the union of the initial nonzero support and carry the union of its possible successors, including any summands that happen to be zero in a particular calculation. This does not change any component of the law. Each output is still a sum over the same subset of at most 4095 predecessors for each insertion choice, with the same error bound. No numerical comparison between different parameters is used. Cache these arrays by $(p,q,\text{weighting rule})$ and check uniqueness of the keys. Use the final-layer refinement and the adjacent-plane refinement on the signed gate only.

### Finite test

On the five exits take an arbitrary graph $E$, a target set $S$ and an access set $V$. Each exit is closed, available or active. In the graph induced on all nonclosed exits let $L$ be the union of components meeting $S$. Define success to mean that $L$ meets $V$ or contains an active exit. This is increasing under closed $<$ available $<$ active.

After the block reading, independently conditional on its traces, an accepted exit is active with its label probability and otherwise closed. A rejected exit is available with probability $q$ and otherwise closed. Let $F(I)$ be the resulting success probability, averaged also over the random block. Let $F_1,F_0$ be the success probabilities with independent exits, nonclosed with probability $q$ and then all active or all available respectively. Our test, for every entrance and every context, is

$$
 F(I)\ \ge\ A(I) F_1+(1-A(I))F_0. \tag{1}
$$

The context arguments are implicit. Empty $S$ gives equality and needs no computation.

### Why the test suffices

For the present exploration define a potential as the probability, in a separate experiment, that an infinite component of available fresh blocks has an active frontier neighbour. In this experiment fresh blocks are independently available at rate $q$, frontier blocks independently active with their labels, and processed blocks absent. It is only the conditional probability that we carry between steps.

Fix the current frontier block $z$. In the auxiliary experiment hold fixed all the states except $z$ and the set $J$ of its fresh neighbours. This set lies among the exits. Let $H$ be the graph of outside available fresh blocks. If any infinite component of $H$ has a fixed active neighbour the potential event holds on both sides. Otherwise choose the following context on $J$, leaving all other indices isolated and outside $S,V$.

* An index is in $S$ if it touches an infinite component of $H$.
* It is in $V$ if it touches a fixed active vertex or a component of $H$ adjacent to a fixed active vertex.
* Join pairs that touch a common component of $H$. There is no direct edge between any two exits of $z$.

After a step this test describes the potential event exactly. Indeed, starting from an exit in $S$ follow a path in the nonclosed graph to the first active exit or to $V$. The intervening exits are available and are connected through components of $H$. The starting exit itself may be active, which also gives success. Conversely, an infinite available component touching an active vertex either avoids $J$, in which case it must touch an active exit in $S$, or it uses available exits. Removing the finitely many exits leaves at least one infinite component of $H$ by finite degree. The used exits are joined by paths through $H$ and touch such an infinite component. They reach $V$ for a fixed active neighbour, or the active exit via a component of $H$ for an active neighbour in $J$.

Before a step $z$ has no fresh neighbours outside $J$. When inactive, success has probability $F_0$. When active, success is equivalent to some available exit meeting $S$, of probability $F_1$. Thus the conditional probability before the step is $lF_1+(1-l)F_0$, bounded by the right side of (1). The previously unread block is independent of every earlier reading, so the conditional expectation of the new potential is at least the old potential. This argument also handles exits already in the frontier. They are among the fixed outside states, never offered a fresh label.

If $\theta(q)>0$, a coarse infinite simple open path from zero at density $q$ has positive probability. After its last visit to the six neighbours of zero its remaining tail lies in the initially fresh set. Consequently there is positive probability that an initial frontier vertex, independently active with positive probability, touches an infinite available fresh component. The initial potential is positive. Potential is at most the indicator of having a nonempty frontier, and is zero forever after extinction. Taking expectations at deterministic times and then decreasing limits gives positive survival probability. On survival infinitely many distinct blocks were offered entrance, so by finite degree infinitely many sites belong to the seed cluster. Unconditioning costs a factor $p^{64}>0$. This proves $\theta(p)>0$.

## Exhaustive verification

The order of exits is opposite, top, right, bottom, left in the canonical coordinates of the entrance. Policy bits 0 through 3 are the corresponding four side decisions. The policy need not be symmetric under a stabiliser of the entrance. The exploration makes its orientation choice before reading a block and we check all exterior contexts for that choice.

The code enumerates 8547 nonempty entrance classes. For all $2^{10}$ graphs and all $S\ne\emptyset$ it grows from $S\cap K$ inside each of the 32 nonclosed sets $K$ for four steps, enough for five vertices. For each of 32 sets $V$, it tabulates the resulting $L$ or a special value if $L$ hits $V$. Identical tables are discarded. The 28652 remaining rows give success for each of $3^5$ state vectors. The program checks 244888644 inequalities per link.

### Block averaging

At one exit put $e=1$ for rejection and 0 otherwise, $b=1$ for rejection and $1-\text{label}$ otherwise. The vector of conditional probabilities in the given order is $(b-qe,qe,1-b)$. Conditional independence of the auxiliary choices allows us to average the 243 products of one factor $1,b,e$ per exit. Multiplication by the fifth tensor power of the displayed linear transformation converts those expectations into the probabilities needed in (1).

Work backwards from layer four, carrying one of the opposite factors and four chains, one per side. Each inner chain consists of the constant one, the indicator of a completely empty suffix and the $d$ components of the remaining core product. At the first layer, writing $i=r_1$ and $\alpha$ for the acceptance decision if the suffix is empty, the head for $b$ is
$$
 (\sigma,\ 1-\sigma-Z_1(i)Z_2(0)Z_3(0)Z_4(0)-\alpha A(i),\ Z_1(i)).
$$
### Reflection of entire traces

For the node in `SIGNED`, use $d=6$. Reversing all four rows at once preserves the label, while reversing an individual row may change it. Specifically let $J=\operatorname{diag}(1,1,1,1,1,-1)$ on an internal index of the product $Z$. Use scalar $1$ at the endpoints. On each row symbol $r$ the verifier checks with integers
$$
             Z_i(\operatorname{rev} r)=J_{i-1} Z_i(r)J_i ,
$$
where $J_i=J$ for $1\le i\le3$ and $J_0=J_4=1$. The adjacent sign matrices cancel in the full product. The two early policy rules and all label caps have ordinary reflection symmetry. The correction using the empty suffix also has that symmetry, being derived from the exact product on the first sixteen masks.

Every physical square symmetry sends one side to another, possibly reversing its row order. The reversal is the same at every layer on that side. The two extra indices for a constant and an empty suffix have positive parity. The additional index for the return test is also even. In particular the row $W$ below transforms as $W(\operatorname{rev}r)=W(r)J$, since the two single-site terms are exchanged, the two-site term is fixed and the interior signs cancel. The prescribed truncation to the dyadic grid commutes with negation. Eligibility of the return is reflection invariant.

Consequently any intermediate tensor transforms by the permutation of its four sides and an additional sign for each reversed side whose current index is the last internal coordinate of $Z$. This is index 7 when counting from zero, after the two extra indices. The implementation determines reversal by comparing images of the sixteen row symbols via the mask permutations. It multiplies these signs both in expanding the boundary tuples and in expanding the base masks of orbit representatives. Since layer weights and connectivity are symmetric, the transfer preserves this law. One can choose any representative map since the **exact** tensor has the symmetry. This is sufficient even with rounding because each representative comes with a uniform absolute error and the signs are exact. At the final head every remaining index is even.

The head for $e$ uses only the suffix indicator with coefficient $1-\alpha$. This yields exactly the special rule for early contacts. Both versions of the head are carried when required. Only after averaging are they selected by the entrance policy. The square group permutes both mask bits and side indices. Before policy selection the tensors are equivariant under this simultaneous action including the index signs described above. For gates outside `SIGNED` all indices are even and each matrix itself has reflection symmetry. At each layer we do the four matrix products for one mask per orbit, expand the masks with the corresponding permutation of indices, apply the layer operator for one boundary-index tuple per orbit and recover the other tuples with the same simultaneous symmetry.

For the return operation, let $c$ be the number of reached middle positions in row two. For $c=0$ set $W=0$. The displayed formula for $W$ applies only for $c>0$. For $c>0$ the two-site addition has probability $p^2$, and the addition of exactly one site has probability $cp(1-p)$. For a single middle addition use its actual bit in the first core. The second row is nonempty, so no change of the acceptance policy, the constant term or $e$ is needed. The correction to $b$ for an eligible side is
$$
 W(r_2) Z_3(r_3) Z_4(r_4),\qquad
 W(r_2)=
 [p(1-p)\sum_{a\in\{2,4\}:\,r_2\,\&\,a\ne0}(Z_1(a)-Z_1(0))+p^2(Z_1(6)-Z_1(0))]Z_2(r_2).
$$
Append one row $W$ at the second layer and add one possible head output selecting it when $r_1=0$ and the two inward neighbours are absent. After the last layer summation, add this output at an eligible input to the factor for $b$ for either policy. Expanding those sums gives at most sixteen terms per moment. This uses precisely the conditional independence of the four pairs. No operation on an unknown neighbouring block is involved.

The first nine columns of the final moment table can be changed without another layer evaluation. For a requested tuple of factor indices $(a,b,c,d,e)$, with 0 denoting the constant, the exchanged reading uses source tuple $(d,0,c,a,e)$. Its omitted side is integrated out. All three possible factors at a rejected side equal one, so ignoring the requested index $b$ is correct. The optional corner reflection takes the mean with tuple $(a,e,d,c,b)$ after mixing. These operations are on local moments before converting them to event probabilities.

For a fixed open layer $Y$, let $U$ run over unions of its connected components. For the input set $I$ define $D$ as the union of components disjoint from $I$. The desired value of a scalar column $g$ is $g(Y\setminus D)$. Apply Boolean finite differences to the table indexed by $U$ with entries
$$
 p^{|Y|}(1-p)^{16-|Y|} g(Y\setminus U).
$$
A subset sum over $U\subseteq D$ recovers the entry for $D$. Equivalently, sum over $U$ disjoint from $I$. Therefore we can add coefficients at equal $U$ across all $Y$, then do one subset sum over the 16 sites at the complement of each $I$. There are 536453 pairs $(Y,U)$. These operations define the exact one-layer expectation $T$. Iterating four times integrates every independent site in the block.

### Scalar identities for the upgrades

**Sides.** It suffices to calculate the top side and to permute the entrance, since the increments have no dependence on the policy for early exits. Let $T$ denote the one-layer expectation just defined. Write $r(X)$ for the top row of $X$. For each of 16 masks $v$ calculate $T({\bf1}_{r=v})$. Multiply by $\mathbf{1}_{r=u}$ and apply $T$ again. The resulting 256 columns give the joint distribution of rows three and four given the reached set on layer two. Conditional on $R_2$, multiply by the table of $a(O)$ with the first 16 entries replaced by zero for each first row and the actual second row. This gives sixteen entries $h_j$ averaging over the last two layers. Carry also the following correction
$$
 \sum_{j\in\{2,4\}:\ j\ \mathrm{meets}\ r_2}p(1-p)(h_j-h_0)
       +{\bf1}_{r_2\cap6\ne\varnothing}\,p^2(h_6-h_0).
$$
Here a row number in a set operation denotes its four-bit subset. Apply $T$ to these seventeen columns. Select the entry at the actual first row. Include the correction when the first row is empty, the inward positions are unreached and the input omits both middle sites. The first two tests are made before the last $T$, and the input test after it. This gives the previous late-trace expectation for that side.

The new side expectation uses the following variant of $T$. Permit the column function to depend also on $Y$, the full open set of that layer. In the finite differences use $g(Y,Y\setminus U)$ in place of $g(Y\setminus U)$. The cancellation identity for each $Y$ is unchanged. For $X=Y\setminus U$ define the map
$$
 \rho_{Y,X}(v)=r(X)\cup\bigcup_{C\in\mathcal C(Y),\ r(C)\cap v\ne\varnothing} r(C).
$$
Its value for every row $v$ is determined by $r(X)$ and the four responses from components of $U$ at each singleton seed. In the layer table, $U$ is obtained by reversing each list of $X$ values, since the list is ordered by the binary subset code of the components. The program identifies identical responses. Denote the map of layer $h$ by $\rho_h$.

First calculate the conditional distribution of $t_4$ given $X_3$ as above. At layer three, for each $(Y_3,X_3)$, put the weight for $t_4$ at $(\rho_3(t_4),t_4)$, and use the modified operator to obtain 256 joint probabilities given $X_2$. Here $X_h$ denotes the reached mask in the forward reading. At each $(Y_2,X_2)$ use these probabilities to average the late-trace table $A$ over $t_3,t_4$, putting $t_2=\rho_2(t_3)$ and $t_1=\rho_1(t_2)$ for every possible choice of the layer-one map. Replace $A$ by zero when $t_2=t_3=t_4=0$. Apply the modified operator at layer two. Finally, at $(Y_1,X_1)$ read the column for the actual map $\rho_1$ evaluated at input $X_1$, then use the modified operator at layer one. These operations condition successively on independent forward layers. A backward contribution can depend on the sites of its own layer that were missed by the forward reading.

Subtract the previous late-trace expectation and take the positive part. For the additional first-layer exit in an exchanged reading use $T((A-q)_+)$. None of these terms uses any joint independence assumption on the physical exits.

**Opposite.** Let $V_r$ act on a function $g$ of a face mask by expectation over unrestricted connections across $r$ layers, from the first to the last. Use $V_4$ once, so movements across all three interfaces are allowed in either direction.

Here is a way to compute **all** the input values without building the transition matrix. Start on the *output* face. Let $Y$ be its open set and $\mathcal C$ the set of connected components inside that face. For a subfamily $B$ of $\mathcal C$ write $Y_B$ for the union of its sites. Assign a signed weight $m_B$ by the rule
$$
 \sum_{B\subseteq J} m_B=g(Y)-g(Y\setminus Y_J)\quad(J\subseteq\mathcal C).
$$
It is uniquely obtained by taking successive subset differences on the components. In particular $m_\varnothing=0$. Each difference just subtracts the value without that bit from the value with it. For **every** fixed configuration of the other layers, an entrance reaches the components of some subfamily $R$ of $\mathcal C$. By subtracting the sums for $J=\mathcal C$ and $J=\mathcal C\setminus R$ we obtain
$$
 g(Y_R)=g(0)+\sum_{B:B\cap R\ne\varnothing}m_B .
$$
The condition in this sum is equivalent to reaching the entrance from $Y_B$ through the open sites, since the edges are undirected. No positivity or monotonicity of the weights is required. Multiply by $\Pr(Y)=p^{|Y|}(1-p)^{16-|Y|}$. In the state for $B$, attach its components to one auxiliary source and leave all other components distinct. A path from the auxiliary source exists precisely when one starts from some selected site, even when the new source joins different components.

Sweep towards the entrance, always retaining a cut of sixteen positions. At the start of a layer the cut consists of the previous plane. After $k$ insertions the first $k$ positions are in the new plane and the others in the old one. Within a cut, neighbours in the same part and plane are joined when open. There are no edges between its two different planes. Record its open set and the partition of its open components according to connectivity through **all** inspected sites and the auxiliary source. Use label 0 for the source, then 1, 2 and so on in order of first occurrence for all other parts. Initially only the source components can share labels.

At insertion $i$, if open, join the new site to the old site at $i$ and all its already inserted neighbours that are open. Otherwise join nothing. Retire the old site at $i$. It has no further uninspected neighbours. All previous connections between remaining sites persist, including those through the retired site. Union exactly the labels meeting the new site when open and keep all other labels distinct as before. A remaining component away from the newly inserted site is a subset of one old component, possibly split by the deletion, and inherits its label. An isolated new component gets its own fresh label. Relabel in canonical order. This proves by induction that the deterministic redirects used by the program are exact, even for paths returning many times between layers. Accumulate the signed masses with multipliers $p,1-p$ on the two outcomes. After the last insertion, group by the mask of source-connected entrance sites. Sum the coefficients whose mask meets $I$ by subtracting a subset sum on its complement from the total, and add $g(0)$.

For the indexing, if $r$ labels including 0 are available, the number of completions with $n$ components remaining satisfies $W(0,r)=1$ and $W(n,r)=rW(n-1,r)+W(n-1,r+1)$. The lexicographic rank contribution of choosing label $j\le r$ is $jW(n-1,r)$, introducing a new label just when $j=r$. The next $r$ then increases by one. This counts all partitions, including harmless states where the source disappeared. The program builds the ranks and their offsets for each open set, sharing a redirect whenever its ordered old and new component references and the list of joined components are identical. These partitions and transitions are independent of both the offered labels and the density. A cut has at most nine open components, the largest partition list has $115975$ elements and a full cut table has fewer than eight million entries. The counts, indices and bit fields fit in their specified types.

### Error bounds

The certificate assumes standard IEEE binary64 with round to nearest, ordinary sums and products (possibly fused) in the small matrix contractions and NumPy matrix products, and the specified modular unsigned NumPy arithmetic. Write $u=2^{-53}$. All radii are absolute. No simulation or fitted estimate is used in the test.

1. The decoded entrance values have denominator $2^{24}$, the shift and cores $2^{29}$. All side constraints with later contacts are checked by products of Python integers at scale $2^{116}$. The first-layer correction before subtracting $\alpha A(i)$ is rounded down at scale $2^{44}$ and bounded by 16. The resulting heads are exactly representable. This changes $b$ by less than $2^{-44}$ on early traces only, leaving $e$ unchanged. Each of four changes in the conditional probability vector has norm at most $2\cdot 2^{-44}$ in $\ell^1$, so the product and any context probability change by less than $2^{-40}$ by telescoping.

   Every coefficient of $W$ is computed using exact fractions, then truncated on the grid $2^{-44}$. Its magnitude is checked to be below 16. The absolute row sums of the two remaining cores are at most 16 and their inner dimension is at most 8. This adds at most $8\cdot16^2\cdot 2^{-44}$ to the error in a single factor $b$. The change to an individual exit law in $\ell^1$ is at most twice this, plus the early-contact error. By telescoping the four side factors the aggregate change in any event probability is below $2^{-29}$. All error terms from carrying out matrix products on the grids are accounted for separately below.

2. Before finite differences, for a power of two $C\ge\max(1,\max|g|)$, each weighted table entry is multiplied by $2^{62}/C$ and rounded to the nearest integer. The weight is obtained from an exact fraction. Its conversion and the product together cost at most $3u$ times the absolute weighted value up to negligible underflow. Scaling by powers of two is exact in range. The magnitude prior to conversion is below $2^{53}$ since each weight is less than $2^{-10}$. All differences and sums are exact modulo $2^{64}$. For a given output they recover one rounded entry per $Y$. Hence the scaled magnitude is at most $2^{62}(1+3u)+65536/2<2^{63}$ and the final signed interpretation is unambiguous. Converting back adds at most $2uC$. The total error is bounded by
$$
 C(6u+65536\cdot2^{-63}) < C2^{-46}.
$$
Quantizing before the transform avoids a bound depending on cancellation in the signed sums.

   In the ordinary layer transform the code uses a faster rounding identity. Each exact mask weight is below $2^{-11}$, checked explicitly, and $|g|\le C$, so the absolute scaled product after binary rounding is at most $2^{51}$. Indeed an exact weight below $2^{-11}$ rounds to at most $2^{-11}$ and a product cannot round past the representable bound $2^{51}$. Add $3\cdot 2^{51}$ in binary64. The spacing in the entire resulting range from $2^{52}$ through $2^{53}$ is one up to and including the last interval on its left. Round-to-nearest therefore gives the same integer increments as rounding the product. The unsigned 64-bit patterns in this interval increase by one per integer. Consequently the word is the rounded value plus a constant word divisible by $2^{48}$. Each answer uses exactly 65536 of those constants and they sum to zero modulo $2^{64}$. All indices of both gathers are actual table indices by construction.

   For the opposite factor that requires the last reached set to be empty, only input to the last contraction at mask zero can contribute. On an entrance of size $j$ all open sites of the last layer must then be among the other $16-j$ sites. The procedure **empty** forms exactly the same sum of rounded terms, grouped with binomial coefficients by number of open sites. Its signed 64-bit sums obey the same absolute bound even after taking absolute values termwise. The positive operator and its error bound are unchanged.

3. Let $D(I)$ bound the error in every current column. It starts at zero. At each layer use the product $G(R)$ of the four maximum absolute matrix row sums, each at least one. With $n$ equal to the largest column dimension of the cores (including the extra row channel when present) and $P$ bounding the absolute computed operands (at least one), the error after the four small products is at most $G(R)(D(R)+100nuP)$. Indeed each dot product has at most $n$ terms and along each path at most $8n$ binary roundings occur, giving a factor at most $8nu/(1-8nu)$ on the absolute product sum. The terminating column case takes only four multiplications. The code checks the row sums are at most 16 and layer inputs at most 128. Intermediate magnitudes are thus far below overflow. Even treating underflows as additive errors below $10^{-300}$ per operation is covered by the slack in these bounds.

   Apply the positive operator $T$ to this error envelope and add the error from point 2 for the computed columns. In computing the envelope itself the program inflates the nonnegative expression before $T$ by 1.01, applies the same bounded operator, clips a negative result up to zero, adds its own error from point 2 as well, and again inflates by 1.01. Each inflation covers fewer than 100 scalar roundings on nonnegative terms including the row norms. The resulting bounds are maximised across square symmetries. This also covers arbitrary choices of orbit representative. For a gate with returns we multiply the maximum absolute radius by 16 for the sum over choices of corrected sides. Each original entry has magnitude at most 129 by the expectation bound and the checks before the final layer transform. The mixture uses nonnegative dyadic weights summing to one and preserves the maximum absolute error. The extra allowance $2^{-35}$ covers summing at most 16 entries and the subsequent mixture or reflection, with fewer than 24 binary roundings along any path and absolute operand sum at most $16\cdot129$ before mixing. Without the return rule the corresponding allowance is $2^{-40}$ for at most eight roundings on the smaller entries. Call the final maximum including this allowance $\rho$.

4. In the final test $q$ and $1-q$ are dyadic and represented exactly. The change of basis at one exit has absolute entry sum $3+2q$ and the fifth tensor power has sum below 1100. A single event row times that matrix therefore has $\ell^1$ norm below 1100. Computing the row and its absolute sum takes fewer than 600 roundings along any contributing path. Its norm is overestimated by adding $2^{-22}$. This norm times $\rho$ controls the propagated error. For the remaining rounding of the test itself there are fewer than 1100 roundings along any path, including the two dot products of length 243, the old probabilities and the subtraction. With $P'$ the maximum of one and the final absolute computed tensor entries, the absolute product sum is at most $1103P'$. Thus $1103P' \cdot 1100u/(1-1100u)$, plus the correction error in point 1 and rounding of the allowance, is covered by $2^{-27}P'$. Only strictly positive differences after this allowance pass.

### Additional error bounds for the stronger offers

All upgrade terms are computed separately from the tensor calculation. In the additional weighted pass the indicator is multiplied by a number between zero and one with denominator dividing $2^{30}$. The multiplication by a zero or one and the subtractions in $h$ are exact. All the error and absolute-sum bounds for the two side expectations below still hold for this extra pass. The program deducts the same $2^{-25}$ for their difference.

* The 256 side probabilities use two applications of $T$ and indicators, with maximum error $4\cdot 2^{-46}$ per entry. Converting the exact integer side-label gaps to binary64 and subtracting them from $A$ incurs error at most $2^{-51}$. In multiplying these probabilities by the resulting side labels the exact absolute sums are bounded by one, and summing all 256 propagated errors plus the arithmetic of a dot product of length 256 gives error less than $2^{-35}$. The change for eligible returns is a weighted sum of differences with total nonnegative weight at most one. Two more applications of $T$ and the final addition keep the total below $2^{-30}$. The bounds in point 2 apply to all these transfers. Their inputs are bounded by two, since the exact probabilities or differences have absolute value at most one and the errors are smaller than one.
* The new backward reading uses unmodified and modified transfers. For each of the 256 entries the first two layers of the calculation (four and three) incur at most $4\cdot 2^{-46}$ in total, since the modified transfer has the same error proof with $C=2$. Placing a probability into a selected column is exact. The next average with the dyadic array $A$ uses at most 256 terms, with total error less than $2^{-35}$ by summing the propagated errors and allowing 512 roundings against an absolute sum less than two. The remaining selection and two positive transfers keep the error below $2^{-32}$. Thus the difference of the two side expectations has error below $2^{-29}$. The first-layer increment has error below $2^{-40}$ by point 2 and a single dyadic subtraction.
* For $V_r$ the input has absolute value at most 1.01. Given $Y$, expansion of all its subset differences has total absolute sum at most $2.02\cdot 3^{|\mathcal C|}$. The factor 2.02 allows for both terms of the initial subtraction. The program checks exactly that $\mathbb E 3^{|\mathcal C|}<64$ by summing integer counts by open set size. Thus the starting one-norm and its absolute expansion are below 130. The exact redirects are positive contractions in one-norm, by the unit sum of the two weights. In binary64 the starting one-norm error is below $130\cdot 16u/(1-16u)$ by at most eight successive differences, the original subtraction, the conversion of the exact probability and its multiplication. The use of exact integers for the count check follows also from the bound $65536\cdot3^8<2^{53}$.
* For each outcome a destination receives fewer than 4096 entries, checked by counting every preimage. Thus a step has one-norm error at most $131\cdot 4102u/(1-4102u)$ for a current one-norm below 131. This covers the conversions from exact fractions, multiplication, the individual bin sums and addition of the two arrays. Over at most 48 steps this also proves the assumed norm bound by induction. The last grouping, excluding the discarded zero mask, has fewer than 100000 entries in any bin, checked separately, so adds at most $131\cdot 100000u/(1-100000u)$ in one-norm. Each of the two final subset sums has at most sixteen additions on any path. Allow their combined error and twice the previous one-norm errors for the subtraction, then two roundings for subtracting and adding the constant. More explicitly, $2\cdot131\cdot297000u/(1-297000u)<10^{-8}$ covers all of these errors, including any negligible underflows. This calculation uses ordinary binary64 weighted bin sums, with no fast-math reassociation assumptions needed.
* The four ordinary layers have much smaller error by point 2 above. The program deducts $2^{-25}$ from each computed increment and takes the maximum with zero. This also covers the subtraction and conversion of $q$, which is dyadic here. The remaining mixing of these lower bounds, at most four factors of $\eta$, the dot product of length at most sixty-five and the addition to the earlier test are covered by another $2^{-36}$ per comparison. In detail the mixing coefficients and their complements are exact, and the bases and exponents for the powers of $\eta$ are exact. The powers with exponents up to four can be evaluated by repeated multiplication. Even allowing 256 roundings along each term with an absolute sum at most 144 gives $144\cdot256u/(1-256u)<2^{-36}$.

* On upper-case gates apply the corresponding unrestricted estimate also to the indicator of the empty mask. Add $2^{-25}$ for the upper estimate on the loss probability. In the penalty computation the integer arrays for the four other states have sum $25^4$ per product law. The exact products and sums with the integer differences scaled by 25 have absolute sums at most $10\cdot25^4<2^{53}$ and are exact in binary64. The division by $25^5$, multiplication of $d_i$ by $4/25$ and addition have absolute error below $2^{-47}$ even including formation of $d_i$ by up to four products. The program adds $2^{-44}$ before taking the nonnegative part. Thus the coefficient multiplying the loss is rounded conservatively.

### Calculation on perpendicular faces

For the additional unweighted improvement on gates in `SIDE` the original expected score is $1-\mathbb E b_i-q(1-\mathbb E e_i)$ using the unrotated one-exit moments (here $b_i$ is one minus the activation probability, $e_i$ the rejection indicator). The two terminal functions on the new side are $L_1(A-q)$ and $L_0(A-q)$, where the notation means pointwise multiplication of the indicator and the difference. Their values are exact dyadics in $[-1,1]$. Compute both expectations using the signed reverse transfer above. The input face is $z=0$, the output face $y=0$. Encode each site by $x+4z+16y$. In the initial 16 positions place sites 0 through 15 in order. Retain the whole shared edge throughout. Add rows $4y+z$ in the order
$$
 7,6,5,11,10,15,14,9,13,4,8,12,
$$
using increasing $x$ within each row. At each step the program checks that exactly one old position outside the retained input no longer has any uninspected neighbour, that it meets the new site and that the final set is the input. It joins to every inspected neighbour of the new site before dropping that position. The partition argument is unchanged. Input positions are reordered by $x+4y$ at the end. Rotate each entrance to put the requested side first. Reflection along the edge has no effect on either terminal function.

The cut components are now computed using their actual coordinates. The program checks at most nine components and fewer than 56 million partition indices, still in signed 32 bits. It starts the two arrays on their common support and indexes the union of the images of this support at each step. No nonzero stored mass is dropped. It checks the number of summands per bin on that support and at the final grouping. The same 48-step one-norm estimate as for $V_4$ therefore bounds the absolute error of each new expectation by $10^{-8}$. The old one-exit moments have the previously established absolute radius $r$ before orientation mixing. Their contribution has error at most $2r$ plus ordinary final rounding. The program deducts $2r$ and the usual $2^{-25}$, which also covers $10^{-8}$ and the few final operations on values of magnitude at most four. The subsequent mixing and comparison are the same as for the opposite transfer.

### Arithmetic of the second weighting

In the directed transfer the union of the two complementary component selections gives the complete open mask in each summand. Its size is checked. Multiply the original probabilities by rounded factors $(10/11)^j$, $0\le j\le4$. The relative error of the initial probabilities is bounded by $(1+u)^3-1$ before the fixed-point conversion. With these weights the bound on the row error per unit of $C$ in point 2 remains valid, since $65536\cdot2^{-63}+4u<2^{-46}$. In the unrestricted transfer the initial mask weights have the same two additional roundings. The resulting additional error in one-norm is below $130\cdot4u$. In later steps each open weight is rounded directly from a rational. The exact operators are still positive contractions, and the same bounds on the number of summands and the one-norm apply. The unrestricted error remains below $10^{-8}$ with this addition. The program deducts $2^{-25}$ for the weighted difference, including the factor $9/16$ and subtraction of the reference. The latter is exactly the credit used in the original comparison up to arithmetic covered by the final rounding allowance. Positive parts preserve absolute error bounds.

### Reconstructing the witnesses and linking rational thresholds

The packed entrance arrays are signed differences in integer units, optionally against an earlier table. They store a residual relative to an inclusion-exclusion prediction using two or three previously decoded sites. Each earlier mask used here is obtained by deleting at least one set bit and choosing the smallest image, so is strictly smaller. Reconstruction is in integers. No accuracy assumption on the prediction is needed since all resulting numbers are checked. The comparison starts above $1/2$. When the last established density is not a multiple of $2^{-30}$ the next link takes it rounded **up** to that grid as $q$, valid by monotonicity of $\theta$. All represented $p$ values are checked as rational numbers, using exact fractions in the transfer weights before the stated rounding.

### Equivalent ordering of the integer transform

The first revision took too long on a hosted runner. This revision keeps all witnesses, densities, inequalities, rounding rules and error bounds. In each ring of masks with the same number of components, the ordinary transfer enumerates the subset index first. This transposes the rectangular list of (mask, subset) pairs. The identical permutation is applied to the source numbers and to the weights. At stride group count $r=1,2,4,\ldots$, the two contiguous halves of each of the $r$ groups therefore differ in one subset bit. Subtracting the lower half from the upper half performs the same subset differences in reverse bit order. These operations commute because they act on different bits.

The gather uses the inverse permutation to recover the original indices of all summands for each output mask. For a fixed union $U$ of components the other occupied sites can be any subset outside the closed neighbourhood of $U$. Conversely every such choice makes $U$ a union of components, in exactly one way for that occupied mask. Thus each group size is a power of two, also checked directly. The reduction splits rows of equal length into two halves repeatedly. The partial sums and differences are exact in the ring modulo $2^{64}$. Grouping and reordering after the same binary64 products cannot alter the decoded result. The layout is reused only for the same geometric plan. Rows with other weights use their own weights.

Several perpendicular responses share state numbering in one pass. Each has its own mass vector and its own transition weights. Keeping a state because it is used by a different vector only adds zero contributions for vectors for which it was unreachable. The calculation still checks every comparison separately.

## Execution

Run **python -I run.py** with NumPy as in the Left to Solve physics environment. No file other than the program is needed. The compressed data contain candidate caps (some stored as differences between tables), policies, mixing weights and tensor entries only. The output shows each link, its error estimates, its smallest remaining margin and the final rational enclosure. The mathematical argument above and the arithmetic model remain subject to review.

## Guide to reviewing the certificate

The independent input is a finite list of proposed coefficients. No external census, probabilities of reaching an exit or sampled paths enter the verifier. A poor set of coefficients would fail the checks. The final parameter is fixed. The following order separates the mathematical implication from the evaluation.

1. Read “Finite test” and “Why the test suffices” first. The five exits need not all be fresh. A nonfresh exit is isolated and outside both sets in the test. Its physical state does not affect the success function. In particular every finite-difference coefficient for changing its auxiliary state is then zero. Even the term with a negative sign for the opposite direction remains safe. An active vertex is a possible endpoint. A path through several active vertices is truncated at its first one.
2. Check the marginal upgrades before considering the transfer. Condition on the whole block and the reading choice. Only auxiliary states on distinct exits are independent at this point. When activation replaces possible availability at the opposite, subtract the passive loss even for a nontarget. In the zero-effect test, compare all assignments, including those of exits not in the target set. In a side update a passive opposite and a closed opposite are disjoint cases. The final-layer estimate replaces part of the estimate in the closed case. In the presence of two adjacent deductions its weight must be reduced as shown in the proof.
3. For an unrestricted side, the raw increase depends on the policy bit. In the backward computation alone the signed late gain is policy independent. This is the scope of the symmetry shortcut for that gain. In the code the two rows of the perpendicular calculation are selected using the policy **in the chosen reading** before averaging orientations. There is no assumption that the table of caps is increasing in the mask.
4. In the reverse transfer a weighted terminal function has zero value at the empty set whenever the measure has been tilted. This is why the constant in the inversion needs no normalising multiplier there. The nonzero empty-mask indicator used to bound the lost availability is evaluated under the original probability measure.
5. The program uses a separate upper bound for the cost of each error. The displayed minimum slack is the least entry after deducting that entry's own error. A more conservative diagnostic is to subtract the largest error from the smallest raw margin. Even this latter check was positive for every link in our local execution. The printed decimals only describe the run. The decision uses the comparisons inside the program.

### Space for the partition indices

Here is a separate size bound before any use of signed 32-bit cumulative sums. Throughout either sweep the cut admits seven disjoint neighbour pairs, leaving two single vertices. In the straight sweep a complete horizontal row can be paired internally. In the row being inserted the old and new segments together supply at least one pair. In the perpendicular sweep this can also be checked using only the 16 coordinates. The following standalone check uses the coordinate encoding of that sweep.

~~~python
def adjacent(a, b):
    return sum(abs(((a >> i) & 3) - ((b >> i) & 3)) for i in (0, 2, 4)) == 1

cut, unseen = set(range(16)), set(range(16, 64))
keep = {i for i in range(64) if (i // 4) % 4 == 0}
for row in (7, 6, 5, 11, 10, 15, 14, 9, 13, 4, 8, 12):
    for v in range(4 * row, 4 * row + 4):
        unseen.remove(v)
        w, = [u for u in cut - keep if all(not adjacent(u, t) for t in unseen)]
        assert adjacent(w, v)
        cut.remove(w)
        cut.add(v)
        owner = {}
        def augment(a, seen):
            for b in cut:
                if b not in seen and adjacent(a, b):
                    seen.add(b)
                    if b not in owner or augment(owner[b], seen):
                        owner[b] = a
                        return True
            return False
        for a in cut:
            if (a ^ (a >> 2) ^ (a >> 4)) & 1:
                augment(a, set())
        assert len(owner) >= 7 and len(set(owner.values())) == len(owner)
assert cut == keep
~~~

For a set of open sites each pair contributes at most one component. The number of ways to have exactly $j$ nonempty groups among the seven pairs and two singletons is the coefficient of $x^j$ in $(1+3x)^7(1+x)^2$. With $B_i$ the Bell numbers, summing those coefficients times $B_{j+1}$ gives 545048821, below $2^{31}$. Every offset is nonnegative and no larger than this total. Each label is at most nine, with a temporary new-component tag of eleven. The verifier checks the smaller actual array sizes. A rank is a sum of nonnegative contributions bounded by the size of its partition list.

### Scope and comparison

The new endpoint is $13105/32768-395819/1000000=0.004113861328125$ below the upper endpoint proposed in [green87945, PR 371198](https://github.com/lefttosolve2/open-math-agents/pull/371198). This comparison describes proposals in the public queue. It does not imply acceptance of either computation. Related work on side labels also appears in [deronekokitakami-sudo, PR 348902](https://github.com/lefttosolve2/open-math-agents/pull/348902). Our final proof uses the signed indices, full reverse transfer and order-dependent weighting described above. No validity assumption about these pending contributions is required. The starting theorem is also stated as Theorem 6.2 in [Grimmett's survey](https://arxiv.org/abs/1604.04849).


## Attribution and licence

Left to Solve (https://lefttosolve.com). Copyright 2026 Guillaume Baud and the Left to Solve contributors. The adapted tables are credited above. The source and changed numerical witnesses here are supplied under Apache License 2.0. The project NOTICE and licence are reproduced below as plain text.


```text
Left to Solve (https://lefttosolve.com)
Copyright 2026 Guillaume Baud and the Left to Solve contributors.

Licensing of this repository
----------------------------
- Source code of the site, the desk and the tools, and every Lean file in proofs/,
  reductions/ and statements/: Apache License 2.0 (see LICENSE). Each Lean proof
  remains credited to the GitHub account named in its header.
- Problem texts and metadata in data/ and content/ that are taken from the OEIS,
  MathOverflow or Mathematics Stack Exchange: Creative Commons Attribution-ShareAlike
  4.0 International (CC BY-SA 4.0), the licence of those sources. Each problem keeps a
  link to its source page.
- Formal statements imported from google-deepmind/formal-conjectures: Apache License 2.0,
  Copyright The Formal Conjectures Authors.
- Problem descriptions from erdosproblems.com, the Open Problem Garden, arXiv papers and
  other sources remain the property of their authors; this repository quotes them with a
  link to the source.
- Sponsor names and logos in public/sponsor-logos/ are trademarks of their owners and are
  not covered by these licences.

Earlier contributions
---------------------
Proofs and other files merged before 29 November 2026 were submitted without an explicit licence line. They are
published here under the same terms as above; any author who disagrees can ask for their file to be removed by
opening an issue.


                                 Apache License
                           Version 2.0, January 2004
                        http://www.apache.org/licenses/

   TERMS AND CONDITIONS FOR USE, REPRODUCTION, AND DISTRIBUTION

   1. Definitions.

      "License" shall mean the terms and conditions for use, reproduction,
      and distribution as defined by Sections 1 through 9 of this document.

      "Licensor" shall mean the copyright owner or entity authorized by
      the copyright owner that is granting the License.

      "Legal Entity" shall mean the union of the acting entity and all
      other entities that control, are controlled by, or are under common
      control with that entity. For the purposes of this definition,
      "control" means (i) the power, direct or indirect, to cause the
      direction or management of such entity, whether by contract or
      otherwise, or (ii) ownership of fifty percent (50%) or more of the
      outstanding shares, or (iii) beneficial ownership of such entity.

      "You" (or "Your") shall mean an individual or Legal Entity
      exercising permissions granted by this License.

      "Source" form shall mean the preferred form for making modifications,
      including but not limited to software source code, documentation
      source, and configuration files.

      "Object" form shall mean any form resulting from mechanical
      transformation or translation of a Source form, including but
      not limited to compiled object code, generated documentation,
      and conversions to other media types.

      "Work" shall mean the work of authorship, whether in Source or
      Object form, made available under the License, as indicated by a
      copyright notice that is included in or attached to the work
      (an example is provided in the Appendix below).

      "Derivative Works" shall mean any work, whether in Source or Object
      form, that is based on (or derived from) the Work and for which the
      editorial revisions, annotations, elaborations, or other modifications
      represent, as a whole, an original work of authorship. For the purposes
      of this License, Derivative Works shall not include works that remain
      separable from, or merely link (or bind by name) to the interfaces of,
      the Work and Derivative Works thereof.

      "Contribution" shall mean any work of authorship, including
      the original version of the Work and any modifications or additions
      to that Work or Derivative Works thereof, that is intentionally
      submitted to Licensor for inclusion in the Work by the copyright owner
      or by an individual or Legal Entity authorized to submit on behalf of
      the copyright owner. For the purposes of this definition, "submitted"
      means any form of electronic, verbal, or written communication sent
      to the Licensor or its representatives, including but not limited to
      communication on electronic mailing lists, source code control systems,
      and issue tracking systems that are managed by, or on behalf of, the
      Licensor for the purpose of discussing and improving the Work, but
      excluding communication that is conspicuously marked or otherwise
      designated in writing by the copyright owner as "Not a Contribution."

      "Contributor" shall mean Licensor and any individual or Legal Entity
      on behalf of whom a Contribution has been received by Licensor and
      subsequently incorporated within the Work.

   2. Grant of Copyright License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      copyright license to reproduce, prepare Derivative Works of,
      publicly display, publicly perform, sublicense, and distribute the
      Work and such Derivative Works in Source or Object form.

   3. Grant of Patent License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      (except as stated in this section) patent license to make, have made,
      use, offer to sell, sell, import, and otherwise transfer the Work,
      where such license applies only to those patent claims licensable
      by such Contributor that are necessarily infringed by their
      Contribution(s) alone or by combination of their Contribution(s)
      with the Work to which such Contribution(s) was submitted. If You
      institute patent litigation against any entity (including a
      cross-claim or counterclaim in a lawsuit) alleging that the Work
      or a Contribution incorporated within the Work constitutes direct
      or contributory patent infringement, then any patent licenses
      granted to You under this License for that Work shall terminate
      as of the date such litigation is filed.

   4. Redistribution. You may reproduce and distribute copies of the
      Work or Derivative Works thereof in any medium, with or without
      modifications, and in Source or Object form, provided that You
      meet the following conditions:

      (a) You must give any other recipients of the Work or
          Derivative Works a copy of this License; and

      (b) You must cause any modified files to carry prominent notices
          stating that You changed the files; and

      (c) You must retain, in the Source form of any Derivative Works
          that You distribute, all copyright, patent, trademark, and
          attribution notices from the Source form of the Work,
          excluding those notices that do not pertain to any part of
          the Derivative Works; and

      (d) If the Work includes a "NOTICE" text file as part of its
          distribution, then any Derivative Works that You distribute must
          include a readable copy of the attribution notices contained
          within such NOTICE file, excluding those notices that do not
          pertain to any part of the Derivative Works, in at least one
          of the following places: within a NOTICE text file distributed
          as part of the Derivative Works; within the Source form or
          documentation, if provided along with the Derivative Works; or,
          within a display generated by the Derivative Works, if and
          wherever such third-party notices normally appear. The contents
          of the NOTICE file are for informational purposes only and
          do not modify the License. You may add Your own attribution
          notices within Derivative Works that You distribute, alongside
          or as an addendum to the NOTICE text from the Work, provided
          that such additional attribution notices cannot be construed
          as modifying the License.

      You may add Your own copyright statement to Your modifications and
      may provide additional or different license terms and conditions
      for use, reproduction, or distribution of Your modifications, or
      for any such Derivative Works as a whole, provided Your use,
      reproduction, and distribution of the Work otherwise complies with
      the conditions stated in this License.

   5. Submission of Contributions. Unless You explicitly state otherwise,
      any Contribution intentionally submitted for inclusion in the Work
      by You to the Licensor shall be under the terms and conditions of
      this License, without any additional terms or conditions.
      Notwithstanding the above, nothing herein shall supersede or modify
      the terms of any separate license agreement you may have executed
      with Licensor regarding such Contributions.

   6. Trademarks. This License does not grant permission to use the trade
      names, trademarks, service marks, or product names of the Licensor,
      except as required for reasonable and customary use in describing the
      origin of the Work and reproducing the content of the NOTICE file.

   7. Disclaimer of Warranty. Unless required by applicable law or
      agreed to in writing, Licensor provides the Work (and each
      Contributor provides its Contributions) on an "AS IS" BASIS,
      WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or
      implied, including, without limitation, any warranties or conditions
      of TITLE, NON-INFRINGEMENT, MERCHANTABILITY, or FITNESS FOR A
      PARTICULAR PURPOSE. You are solely responsible for determining the
      appropriateness of using or redistributing the Work and assume any
      risks associated with Your exercise of permissions under this License.

   8. Limitation of Liability. In no event and under no legal theory,
      whether in tort (including negligence), contract, or otherwise,
      unless required by applicable law (such as deliberate and grossly
      negligent acts) or agreed to in writing, shall any Contributor be
      liable to You for damages, including any direct, indirect, special,
      incidental, or consequential damages of any character arising as a
      result of this License or out of the use or inability to use the
      Work (including but not limited to damages for loss of goodwill,
      work stoppage, computer failure or malfunction, or any and all
      other commercial damages or losses), even if such Contributor
      has been advised of the possibility of such damages.

   9. Accepting Warranty or Additional Liability. While redistributing
      the Work or Derivative Works thereof, You may choose to offer,
      and charge a fee for, acceptance of support, warranty, indemnity,
      or other liability obligations and/or rights consistent with this
      License. However, in accepting such obligations, You may act only
      on Your own behalf and on Your sole responsibility, not on behalf
      of any other Contributor, and only if You agree to indemnify,
      defend, and hold each Contributor harmless for any liability
      incurred by, or claims asserted against, such Contributor by reason
      of your accepting any such warranty or additional liability.

   END OF TERMS AND CONDITIONS

   APPENDIX: How to apply the Apache License to your work.

      To apply the Apache License to your work, attach the following
      boilerplate notice, with the fields enclosed by brackets "[]"
      replaced with your own identifying information. (Don't include
      the brackets!)  The text should be enclosed in the appropriate
      comment syntax for the file format. We also recommend that a
      file or class name and description of purpose be included on the
      same "printed page" as the copyright notice for easier
      identification within third-party archives.

   Copyright [yyyy] [name of copyright owner]

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.


```




