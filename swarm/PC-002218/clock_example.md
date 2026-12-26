# What a first-passage size law can identify

Consider $M$ independent regions, a common delay $a\ge0$ and $k>0$. Normalize the first detection threshold to 1. The following models give the same probability law for detection times at **every** $M$. This is an example about the inference, with no fit to the liquid.

**Activated clock.** After the delay start each region in a basin at level 0. A continuous-time Markov chain can jump to a threshold state of excess free energy $B>0$ in thermal units. Choose rates $q_{01}=\nu e^{-B}=k$ and $q_{10}=\nu$, with $\nu=k e^B$. These rates obey detailed balance for weights $1,e^{-B}$. Stop the chain on the first visit to 1. The waiting time $E$ after the delay is exponential of rate $k$ since the only exit from 0 has that rate.

**Downhill growth.** Each region starts at an independent $U$ uniform on $(0,1)$ and after the delay follows $\dot x=kx$, $x(a)=U$. With unit mobility this is gradient descent on $V(x)=-kx^2/2$. The potential is strictly downhill for positive $x$. Every arbitrarily small positive initial amplitude grows without an activation step.

For the second model the first detection time is $D=a-\ln(U)/k$. For $t\ge a$,

$$
\Pr(D>t)=\Pr(U<e^{-k(t-a)})=e^{-k(t-a)}.
$$

This is the survival function of $a+E$ in the first model. Both survival functions are one for $t<a$. Independence gives $\Pr(\min_i D_i>t)=\exp[-Mk(t-a)]$ above the delay. Integrating the survival function gives $a+1/(Mk)$ in both constructions.

**Several thresholds.** After first detection, continue both models with the same deterministic growth equation from 1. At any level $b\ge1$ the regional crossing time in the activated model is then $a+E+\ln(b)/k$. In the downhill model it is $a-\ln(U)/k+\ln(b)/k$. Taking $E=-\ln(U)/k$ couples the two models so that every regional crossing at every such level agrees, hence also every first crossing in the box. Examples of levels are $1,25/15,40/15$.

This proves non-uniqueness of an interpretation based on the first-passage law alone in this example. In particular, the sign of its size trend does not diagnose activation. The example imposes deterministic inter-threshold delays. It makes no claim that real clusters have those delays, that different regions of liquid are independent, or that a cluster count obeys this growth equation.
