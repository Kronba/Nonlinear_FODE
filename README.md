# Nonlinear_FODE

This project aims to slove the following question:

$$_{C}D^{\alpha}_{0,t}u(t) = \lambda u(t) + f(u(t),t)$$

where $f(u(t),t)$ is a nonlinear term of $u(t)$.

The main content can be divided into four parties, front knowledge, discrete scheme , proof of convegence, and numerical result.

$n=1$:

$$\begin{align*}\frac{1}{\tau^\alpha} \omega_{0} (U^1 - U^0) &= (\lambda + \rho) U^1 - (\rho + \kappa) E_q^n(U) \\&= (\lambda + \rho) U^1 - (\rho + \kappa) (U^1 - U^0) \\&= (\lambda - \kappa) U^1 + (\rho + \kappa) U^0 \\[w_{0} - \tau^\alpha (\lambda - \kappa)] U^1 &= [w_{0} + \tau^\alpha (\rho + \kappa)] U^0 \\U^1 &= \frac{w_{0} + \tau^\alpha (\rho + \kappa)}{w_{0} - \tau^\alpha (\lambda - \kappa)} U^0\end{align*}$$

$n>1$:
$$\begin{align*}
\frac{1}{\tau^{\alpha}} \sum_{j=1}^{n} \omega_{n-j}^{(\alpha)} (U^j - U^0) &= (\lambda + \rho) U^n - (\rho + \kappa) E_q^n(U) \\
&= (\lambda - \kappa) U^n + (\rho + \kappa) (2U^{n-1} - U^{n-2}) \\
[\omega_{0} - \tau^{\alpha} (\lambda - \kappa)] U^n &= -\sum_{j=1}^{n-1} \omega_{n-j}^{(\alpha)} U^j + U^0 \sum_{j=1}^{n} \omega_{n-j}^{(\alpha)}  + \tau^{\alpha} (\rho + \kappa) (2U^{n-1} - U^{n-2}) \\
\text{其中 } b_n &= \sum_{j=1}^{n} \omega_{n-j}^{(\alpha)} \\
U^n &= \frac{1}{\omega_{0} - \tau^{\alpha} (\lambda -\kappa)} \left[ -\sum_{j=1}^{n-1} \omega_{n-j}^{(\alpha)} U^j + b_n U^0+ \tau^{\alpha} (\rho + \kappa) (2U^{n-1} - U^{n-2}) \right]
\end{align*}$$
