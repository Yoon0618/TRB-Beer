
결국 최종적으로 해야하는 것은, 계수 벡터의 시간 진화를 계산하는 것임

$$
\frac{d}{dt} \mathbf{F}(t) = \mathbf{A} \mathbf{F}(t)
$$

필요한 것은 사실상 $\mathbf{A}$ 행렬뿐이다. 계수 벡터는 단순히 $3N$ 차원의 복소 벡터이고, 시간 진화는 LF로 계산한다.

계수 벡터 F는 3가지 모멘트 즉 $n_i, V_{i \parallel}, P_i$의 계수 벡터를 연결한 것이다.

$$
\mathbf{F}(t) = \begin{pmatrix} \mathbf{n} \\ \mathbf{V}_{\parallel} \\ \mathbf{P} \end{pmatrix} \\

\mathbf{n} = \begin{pmatrix} n_1 \\ n_2 \\ \vdots \\ n_N \end{pmatrix}, \quad
\mathbf{V}_{\parallel} = \begin{pmatrix} V_{1 \parallel} \\ V_{2 \parallel} \\ \vdots \\ V_{N \parallel} \end{pmatrix}, \quad
\mathbf{P} = \begin{pmatrix} P_1 \\ P_2 \\ \vdots \\ P_N \end{pmatrix}
$$

행렬 $\mathbf{A}$는 $3N \times 3N$ 차원의 블록 행렬로 구성되어 있으며, 각 블록은 각각 $n, V, P$에 대한 연산자로 작용한다.

$$
\mathbf{A} = \begin{pmatrix} \mathbf{A}_{nn} & \mathbf{A}_{nV} & \mathbf{A}_{nP} \\ \mathbf{A}_{Vn} & \mathbf{A}_{VV} & \mathbf{A}_{VP} \\ \mathbf{A}_{Pn} & \mathbf{A}_{PV} & \mathbf{A}_{PP} \end{pmatrix}

$$

즉 원래의 방정식 형태로 쓰면 다음과 같다:

$$
\frac{d}{dt} \mathbf{n}(t) = \mathbf{A}_{nn} \mathbf{n}(t) + \mathbf{A}_{nV} \mathbf{V}_{\parallel}(t) + \mathbf{A}_{nP} \mathbf{P}(t)

\\

\frac{d}{dt} \mathbf{V}_{\parallel}(t) = \mathbf{A}_{Vn} \mathbf{n}(t) + \mathbf{A}_{VV} \mathbf{V}_{\parallel}(t) + \mathbf{A}_{VP} \mathbf{P}(t)

\\

\frac{d}{dt} \mathbf{P}(t) = \mathbf{A}_{Pn} \mathbf{n}(t) + \mathbf{A}_{PV} \mathbf{V}_{\parallel}(t) + \mathbf{A}_{PP} \mathbf{P}(t)
$$

---

원래 방정식, Beer '3+0' 방정식은 다음과 같다.

$$ \frac{dn_i}{dt} = -n_0 B \nabla_{\parallel} \frac{\tilde{V}_{i \parallel}}{B} - \frac{2en_0}{T_{i0}} i\omega_d \Phi - \frac{2}{T_{i0}} i\omega_d \tilde{P}_i + \frac{en_0}{T_{i0}} \eta_i i\omega_* \delta\Phi - \frac{en_0}{T_{i0}} i\omega_d \delta\Phi $$

$$ \frac{d\tilde{V}_{i \parallel}}{dt} = - \frac{e}{m_i} \nabla_{\parallel} \Phi - \frac{1}{m_i n_0} \nabla_{\parallel} \tilde{P}_i - \frac{e}{m_i} \delta\Phi \nabla_{\parallel} \ln B - 4 i\omega_d \tilde{V}_{i \parallel} - 2 |\omega_d| \nu_5 \tilde{V}_{i \parallel} $$

$$ \frac{dP_i}{dt} = - \frac{2}{3} B \nabla_{\parallel} \frac{\tilde{Q}_{i \parallel}^{LD}}{B} - \frac{10}{3} n_0 i\omega_d \tilde{T}_i + \frac{5}{3} T_{i0} \frac{dn_i}{dt} + \frac{2}{3} e n_0 i\omega_* (\delta\Phi + \eta_i \delta\chi) - \frac{2}{3} e n_0 i\omega_d (2\delta\Phi + \delta\chi) - 2 n_0 |\omega_d| \nu \tilde{T}_i $$

여기서 $f = f_0 + \tilde{f}$, $d/dt = \partial/\partial t + \vec{V}_{\Phi} \cdot \nabla$, $\vec{V}_{f} = (1/B)\hat{b} \times \nabla f$, $\Phi = \Gamma_1 \phi = \Gamma_0^{1/2} \phi$, $\Gamma_0 = 1/(1+b)$,<br>
$b = -\rho_i^2 \nabla_{\perp}^2$, $\delta\Phi = \Gamma_2 \phi = b \partial\Gamma_1 / \partial b \phi$, $\delta\chi = \Gamma_3 \phi = (b \partial/\partial b)^2 \Gamma_1 \phi$, $i\omega_* = \frac{T_{i0}}{eB} \hat{b} \times \nabla \ln n_0 \cdot \nabla$,<br>
$i\omega_d = \frac{T_{i0}}{2eB} (\hat{b} \times \vec{\chi} + \hat{b} \times \nabla \ln B) \cdot \nabla$, $\eta_i = (n_0/T_{i0})(T_{i0}'/n_0')$, $\tilde{Q}_{i \parallel}^{LD} = -2n_0\sqrt{2/\pi} V_{th} (i k_{\parallel} \tilde{T}_i) / |k_{\parallel}|$.

---

이 복잡해보이는 식을 우리가 원래 방정식 형태로 정리한 위위 식과 대응시켜보자.

명시적으로 $n, V, P$에 대한 항들은 바로 확인할 수 있다. 다만, $T_i, \Phi, \delta\Phi, \delta\chi$에 대한 항들은 $n, V, P$에 대한 항으로 변환해야 한다. 

- gyroaveraged 퍼텐셜 $\Phi$과 chi는 준중성 상태 방정식으로 밀도 $n_i$와 연결된다.
- T_i는 아마 p = nT로 알게 될 것이다.
  
그런데, 이 방정식은 선형인가? 우리가 푸는 A 행렬은 꼭 선형이어야 하는가? 아마 아닐 것이다. 내가 선형 방정식을 행렬화하면 선형이고, 아니면 아니다. 그렇다면 내가 직접 eigenvalue_ITG.pdf의 과정처럼 방정식을 선형화해야 하는가?

관련 자료들을 살펴보자.

spec 파일의 방정식과, eigenvalue_ITG.pdf의 선형화 전 방정식은 공통적으로 ExB 항을 가지고 있다($\vec{V}_{\Phi} \cdot \nabla$). 이로 미루어 볼때, 이 방정식은 선형화 전의 방정식으로 보인다. 따라서, 우리가 직접 선형화 과정을 거쳐야 한다.

문제는, 선형화 과정을 설명하는 자료는 없다. ottaviani eq도 바로 뚝하고 선형화된 방정식을 쓴다.

- Ottaviani 논문: 비선형 방정식을 바로 hybrid finite-difference-spectral method로 품.
"The nonlinear terms are computed in real space using a de-aliased fast fourier transform ~FFT! algorithm, and then transforming back to Fourier space with an inverse FFT."

- eigenvalue_ITG.pdf: 선형화된 방정식은 주어지지만, 선형화 과정은 설명하지 않는다.

- 그 외 자료들은 모두 비선형 해석을 하므로, 선형화 과정에 대한 설명은 없다.
---

아마 다행힌 점은, 선형화된 방정식만 있으면 그것을 연산자화, 행렬화하는 것은 쉽다. 적분만 하면 되니까.

따라서 현재의 핵심 문제는 '선형화 과정'이다. 이 과정을 어떻게 해야하는가?

아니면, 애초에 비선형이 내가 풀어야 하는 것일 수도 있다... 하지만 난 한번도 비선형을 풀어본 적이 없다.

---