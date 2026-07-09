# Equations

사용하는 수식들을 정리한 문서.

## Governing equations: Beer '3+0' equations

3개의 모멘트 시간 진화 방정식과, 여러 closure들로 구성된다.

### Moments

$$ 
\begin{aligned}
\frac{dn_i}{dt} &= -n_0 B \nabla_{\parallel} \frac{\tilde{V}_{i \parallel}}{B} - \frac{2en_0}{T_{i0}} i\omega_d \Phi - \frac{2}{T_{i0}} i\omega_d \tilde{P}_i + \frac{en_0}{T_{i0}} \eta_i i\omega_* \delta\Phi - \frac{en_0}{T_{i0}} i\omega_d \delta\Phi \\

\frac{d\tilde{V}_{i \parallel}}{dt} &= - \frac{e}{m_i} \nabla_{\parallel} \Phi - \frac{1}{m_i n_0} \nabla_{\parallel} \tilde{P}_i - \frac{e}{m_i} \delta\Phi \nabla_{\parallel} \ln B - 4 i\omega_d \tilde{V}_{i \parallel} - 2 |\omega_d| \nu_5 \tilde{V}_{i \parallel} \\

\frac{dP_i}{dt} &= - \frac{2}{3} B \nabla_{\parallel} \frac{\tilde{Q}_{i \parallel}^{LD}}{B} - \frac{10}{3} n_0 i\omega_d \tilde{T}_i + \frac{5}{3} T_{i0} \frac{dn_i}{dt} + \frac{2}{3} e n_0 i\omega_* (\delta\Phi + \eta_i \delta\chi) - \frac{2}{3} e n_0 i\omega_d (2\delta\Phi + \delta\chi) - 2 n_0 |\omega_d| \nu \tilde{T}_i
\end{aligned}
$$

### Notations

$$
\begin{aligned}
f &= f_0 + \tilde{f}, & d/dt &= \partial/\partial t + \vec{V}_{\Phi} \cdot \nabla, & \vec{V}_{f} &= (1/B)\hat{b} \times \nabla f,  \\

\Phi &= \Gamma_1 \phi = \Gamma_0^{1/2} \phi, & \Gamma_0 &= 1/(1+b), & b &= -\rho_i^2 \nabla_{\perp}^2, \\

\delta\Phi &= \Gamma_2 \phi = b \partial\Gamma_1 / \partial b \phi, & \delta\chi &= \Gamma_3 \phi = (b \partial/\partial b)^2 \Gamma_1 \phi, & i\omega_* &= \frac{T_{i0}}{eB} \hat{b} \times \nabla \ln n_0 \cdot \nabla, \\

i\omega_d &= \frac{T_{i0}}{2eB} (\hat{b} \times \vec{\chi} + \hat{b} \times \nabla \ln B) \cdot \nabla, & \eta_i &= (n_0/T_{i0})(T_{i0}'/n_0'), & \tilde{Q}_{i \parallel}^{LD} &= -2n_0\sqrt{2/\pi} V_{th} (i k_{\parallel} \tilde{T}_i) / |k_{\parallel}|.
\end{aligned}
$$

$\nu$는 토로이달 닫음 계수이다.

### Closures

- Gyrokinetic Poisson equation

$$
\tilde{n}_e + n_0(1-\Gamma_0)(e\phi/T_{i0}) = \bar{n}_i = \Gamma_1 \tilde{n}_i + (n_0/T_{i0})\Gamma_2 \tilde{T}_i
$$

전자의 단열 반응을 가정하면, 라플라시안 방정식 형태로 변환 가능하다.

- Toroidal closure ($|\omega_d|$)

$$
\approx (\rho V_{ti}/R)|k_\theta \cos\theta + k_r \sin\theta|
$$


## Linearized equations



## Time evolution of coefficient vector

Mid-point leap-frog method를 이용하여 계수 벡터의 시간 진화를 계산한다.

$$
\mathbf{F}_{\alpha, i+1/2} = \mathbf{F}_{\alpha, i} + \frac{\Delta t}{2} \mathbf{A} \mathbf{F}_{\alpha, i} \\

\mathbf{F}_{\alpha, i+1} = \mathbf{F}_{\alpha, i} + \Delta t \mathbf{A} \mathbf{F}_{\alpha, i+1/2}
$$

계수 벡터를 $\mathbf{F}(t)$라고 하면, 시간 진화 방정식은 다음과 같다.
$$
\frac{d}{dt} \mathbf{F}(t) = \mathbf{A} \mathbf{F}(t)
$$

