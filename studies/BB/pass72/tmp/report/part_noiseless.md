## Noiseless check

`code/noiseless72.py` runs the engine's `zero` mode on 2,000 shots per PIR, with every random ideal outcome drawn, and
sends the same rows through the catalyst rule, the joint mirror, GARI-NMS-8 and the forced gap. Results, as follows:

{{NOISELESS_TABLE}}

Every shot is accepted with $\lambda=1$, every detector is 0, the mirror syndrome is empty, GARI predicts no correction
and $F=1$ to double precision. The forced gap of the empty syndrome is the weight of the lightest logical class the
decoder can reach, and on the SD6 PIR it is far above the 30 dB operating cut.

`code/circdist72.py` searched the SD6 $10^{-3}$ mirror for its lightest undetectable logical with stim, exploring event
sets and mechanism degrees up to 4. It found one of weight 3: $X$ on column qubit 27 before its gate-1 layer, $X$ after
it, and the $\lambda$ prior mechanism. That mechanism stands for a catalyst event that hides a single-gate flip from
$\lambda$, which with $[[19,1,6]]_3$ takes a $\hat Z_L$-type error, so the physical distance is unaffected. It shows that
the prior $q_0$ of the current design's rule, about $p$ here, makes the decoder treat a gate-1 flip as nearly as cheap
as one fault. A smaller $q$ would fit this catalyst better, and the rule fixed it in advance.
