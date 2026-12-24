# BOUT++로 Kim의 전역 선형 ITG를 대조하기 위한 준비

**상태는 계산 전 대기다.** 모델과 입력 자료를 조사하고 [자원 예산](resources.md)을 산정했다. BOUT++ 설치·빌드·시험·계산·제출을 수행하지 않았다. 이 폴더에는 실행 파일이나 검증된 `BOUT.inp`가 없다.

목표는 S. S. Kim의 `C:\fusion\materials\SNU Seminar.pdf` 37쪽 식으로 38쪽 왼쪽의 **Cyclone 전역 선형 ITG 성장률 두 곡선**을 비교하는 것이다. 우선 당시 모델과 입력을 확보하는 경로를 권한다. 현재 공개 자료만으로 가능한 범위는 같은 식을 독립적으로 구현해 비교하는 것이다. 원본과의 차이는 결과에 남긴다.

## 확인한 자료와 남은 차이

| 확인 자료 | 확인한 내용과 재현에 미치는 영향 |
|---|---|
| SNU 37–38쪽과 [Kim 외, 2013 워크숍 15–16쪽](https://bout.llnl.gov/sites/bout/files/SSKim_eigensolver_ITG.pdf#page=15) | SNU 38쪽 빨간 사각형은 비Fourier Landau 감쇠, 파란 사각형은 Fourier 감쇠다. 2013년 자료의 Cyclone 패널도 같은 두 범례를 쓴다. 2013년 15쪽 평행속도식은 열유속 드리프트로 표기한다. 이번 식의 기준은 $\nu_5$가 명시된 SNU 37쪽이다. 13쪽의 Ottaviani 비교와 16쪽 TFTR 패널은 제외한다. |
| [Kim 외, 2016 IAEA TH/P3-29, §2.1·§3.1·§4](https://nucleus.iaea.org/sites/fusionportal/Shared%20Documents/FEC%202016/fec2016-preprints/preprint0438.pdf#page=4) | 전역 Beer–Hammett 3+1, 고정 평형, 단열 전자, Cyclone DIII-D 및 TFTR 사례를 기술했다. 선형 비교에 인공 감쇠를 넣지 않았고 평행·토로이달 닫힘에 비Fourier 기법을 적용했다고 보고했다. §3.1 본문의 색 설명은 SNU 범례와 반대다. 곡선의 이름을 기준으로 구분한다. |
| BOUT++ [v5.2.0 예제 목록](https://github.com/boutproject/BOUT-dev/blob/v5.2.0/examples/CMakeLists.txt), [gyro-gem](https://github.com/boutproject/BOUT-dev/blob/v5.2.0/examples/gyro-gem/README.md), [GLF_ITG](https://github.com/boutproject/BOUT-dev/blob/v5.2.0/tools/eigensolver/GLF_ITG/eigensolver_ITG.m) | `gyro-gem`은 Scott의 종당 6모멘트 전자기 모델이다. `GLF_ITG`는 Ottaviani MATLAB 고유값 코드다. [구버전 BOUT-2.0](https://github.com/boutproject/BOUT-2.0/blob/master/tools/eigensolver/GLF_ITG/eigensolver_ITG.m)도 같은 모델이다. [평형 초기화 파일](https://github.com/boutproject/BOUT-dev/blob/v5.2.0/tools/eigensolver/GLF_ITG/eigensolver_init.m)은 여기서 쓰는 CBC 수치를 뒷받침한다. |
| [Ma, BOUT++ 3+1 GLF tutorial](https://bout.llnl.gov/sites/bout/files/Ma_ppt_3%2B1tutorial_v1.pdf) | 실습에 NERSC의 `bout_glf` 저장소, `bout_modomegad` 브랜치, `examples/glfkbm3-1`가 등장한다. Snyder 계열 전자기 모델과 정전기 ITG 시험을 설명한다. Kim의 원본 소스·입력이 여기에 있는지는 확인되지 않았다. |
| [Ko 외, 2023](https://doi.org/10.1016/j.cap.2023.04.005), [KFE 워크숍 자료](https://bout.llnl.gov/sites/bout/files/2023-02/010923_pm-04_bout_workshop_ko.pdf), [Ko 외, 2024 §2](https://iopscience.iop.org/article/10.1088/1741-4326/ad54d5) | 후속 GF2-BOUT++는 온도를 진화시키고, 일부 운동론 항을 생략하며 초점성을 사용한다. 독립적인 비교군으로 분리한다. |

공식 GitHub 조직의 기본 브랜치에서 `ITG`, `Beer`, `gyrofluid`, `Landau`, `SMHS`를 검색하고 위 버전의 예제와 원문을 확인했다. 공개 저장소명과 설명에서 `GF2-BOUT`, `bout_glf`, `bout_modomegad`를 검색해도 Kim의 37쪽과 일치하는 **물리 모듈·격자·입력 덱 세트**를 찾지 못했다. 비공개 저장소나 모든 과거 브랜치의 상태는 알 수 없다. 로컬 `C:\projects\fusion` 아래에서도 `BOUT.inp` 및 관련 GLF·Beer C++ 소스를 확인하지 못했다. 조사한 Windows 셸 경로에 `bout-config`, `mpiexec`, `cmake`가 없었다. 원격 환경은 조회하지 않았다.

## 비교할 조건

수치의 출처는 [신규 설정](../../src_new/config.yaml), [기존 설정](../../configs/default.yaml), [평형 함수](../../src_new/profiles.py)다. 당시 BOUT++ 입력값이 확인되지 않은 곳은 아래와 같이 가정한다.

- $\rho=r/a$, $\rho_*=0.007086026$, $R/a=1.3/0.48$, $\tau=T_i/T_e=1$, $q=0.854+2.184\rho^2$. $\rho_c=0.5$에서 $q_c=1.4$, 자기 전단은 0.78이다.
- $f_0/f_\mathrm{ref}=\exp[-w(a/R)(R/L_f)\tanh((\rho-\rho_c)/w)]$이고 $w=0.3$이다. $R/L_n=1/0.45$, $R/L_{T_i}=R/L_{T_e}=6.92$를 쓴다. 국소 플럭스 튜브만으로는 전역 프로파일의 영향을 측정할 수 없다.
- [모드 선택](../../src_new/modes.py)의 0.2–0.9는 공명면 선택 범위다. [적분 격자](../../src_new/grid.py)는 0보다 큰 반경부터 1까지다. 이 구간을 BOUT++ 경계로 자동 변환하지 않는다. 신규 설정의 $n=4,12,20,28$ 중 $m\le16$ 때문에 20과 28은 공명면이 없다. 기존 설정은 $n=4,8,\dots,48$이다. 두 기본 수열 모두 그림의 여섯 점을 직접 덮지 않는다.
- [기존 대조 코드](../../benchmarks/compare_beer_spectrum.py)의 중심값으로 $k_\theta\rho_i=n q_c\rho_*/\rho_c=0.0198408728 n$을 쓴다. 이 가로축으로부터 추정한 최근접 정수 $n$은 아래와 같다. 슬라이드는 각 점의 $n$을 명시하지 않는다. 표시값과 실제 파수의 최대 차이는 약 0.0048이다.
- 기준 속력은 $v_{ti}=\sqrt{T_{i,\mathrm{ref}}/m_i}=c_{s,\mathrm{ref}}$다. $\bar t=t v_{ti}/a$에서 진폭 로그 기울기가 $\bar\gamma$이면 그림 단위는 $\gamma L_n/v_{ti}=1.21875\,\bar\gamma$다. 이미 이 단위로 읽은 값은 그대로 둔다.

| 추정 $n$ | 계산용 $k_\theta\rho_i$ | 인접 눈금 | SNU 비Fourier 판독 | SNU Fourier 판독 | 계획 $\bar t_\mathrm{end}$ |
|---:|---:|---:|---:|---:|---:|
| 5  | 0.099204 | 0.1 | 0.014 | 0.012 | 480 |
| 10 | 0.198409 | 0.2 | 0.083 | 0.078 | 120 |
| 15 | 0.297613 | 0.3 | 0.121 | 0.114 | 120 |
| 20 | 0.396817 | 0.4 | 0.113 | 0.107 | 120 |
| 25 | 0.496022 | 0.5 | 0.072 | 0.065 | 120 |
| 30 | 0.595226 | 0.6 | 0.021 | 0.013 | 480 |

위 두 열은 [SNU 38쪽 직접 판독 CSV](snu38-cyclone.csv)의 값과 소수 셋째 자리까지 일치한다. 별도로 PDF 쪽 너비를 3,100 px로 두고 왼쪽 150 px, 위 660 px에서 자른 그림을 확대해 교차 확인했다. 세로축의 0과 0.14는 각각 약 1,255 px와 48 px에 있다. 사각형 중심 높이 $y$를 $0.14(1255-y)/1207$로 환산했다. 표식 반폭이 약 14 px라 판독 오차를 대략 ±0.002로 본다. 특히 첫 빨간 점은 파란 점과 겹친다. [기존 2013년 16쪽 판독 CSV](../../results/postprocesses/eigensolver-comparison/literature-eigensolver-itg-page16-cyclone-digitized.csv)의 첫 빨간 값은 0.016759다. 두 출처를 구분하며 어느 값도 새 계산 결과로 간주하지 않는다.

## 원본을 확보할 때 필요한 항목

1. Kim의 정전기 core GLF 소스와 수정한 반경 방향 풀이기, 정확한 BOUT++ 리비전, 패치, 빌드 설정이 필요하다.
2. 두 선에 사용한 `BOUT.inp`, 격자 파일 또는 생성기, 단위 기준, $q$와 자장·곡률·계량·평형 분포, 반경 영역과 모든 경계 조건, 모드 필터, 좌표 및 twist-shift 부호를 확인한다.
3. 평행 및 드리프트 닫힘 각각의 파수 기준, 계수, 합산 범위, 영모드 처리, 드리프트의 공간 곱 순서와 경계 조건을 확인한다. 초기 섭동, 시간 적분 방법, 허용 오차, 성장률 추정 신호·구간과 원시 시계열까지 있으면 그림 판독 오차를 없앨 수 있다.

## 독립 구현의 설계안

기준 후보는 [BOUT++ 5.2.0의 C++ 물리 모델](https://bout-dev.readthedocs.io/en/stable/user_docs/physics_models.html)과 [공식 의존성](https://bout-dev.readthedocs.io/en/stable/user_docs/quickstart.html)인 C++ 컴파일러, CMake, MPI, FFTW, netCDF C/C++다. 실제 빌드 전에 환경과 버전을 고정한다.

1. **기하와 모드** — 원형 동심 자기면, 근축 특이점을 피한 전역 환형 영역 $0.05\le\rho\le1$, 양 끝 섭동과 전위의 동차 Dirichlet 조건을 첫 가정으로 둔다. 원본 경계가 확인되면 교체한다. 안쪽 경계와 바깥 경계를 따로 바꿔 모드 구조와 성장률 변화를 본다. [자기장 정렬 좌표](https://bout-dev.readthedocs.io/en/stable/user_docs/coordinates.html)와 폐자기면의 이동 주기 경계를 쓴다. 축대칭 평형 위 선형식이므로 [`zperiod=n`](https://bout-dev.readthedocs.io/en/stable/user_docs/bout_options.html)으로 $2\pi/n$ 영역을 쓰고, [`filter(f,1)`](https://github.com/boutproject/BOUT-dev/blob/v5.2.0/include/bout/field3d.hxx)로 초기장과 각 우변에 쐐기 기본파의 실수 켤레쌍만 유지한다. 주기만 줄이면 DC와 고조파도 허용되므로 누설을 검사한다.
2. **네 진화장** — [3+1 문서](../../docs/3+1.typ) 2쪽의 정규화된 PDE를 우선한다. $n_1,V_{\parallel1},p_{\parallel1},p_{\perp1}$만 진화시키고 $T_{s1}=(p_{s1}-T_0 n_1)/n_0$로 복원한다. SNU의 녹색 비선형 항은 끄고 청색 열유속과 적색 토로이달 닫힘은 유지한다. 인공 점성·초점성, 소스, 평형 흐름은 끈다. 6–7쪽 투영식의 FLR 교환 근사와 곱미분 생략 여부는 별도 민감도 항목이다.
3. **준중성과 FLR** — $b=-\rho_i^2\nabla_\perp^2$, $\Gamma_0=(1+b)^{-1}$, $\Gamma_1=(1+b/2)^{-1}$, $\Gamma_2=\Gamma_1^2-\Gamma_1$를 쓴다. $[\tau I+(1+\tau)b]\phi=(I+b)[(T_0/n_0)\Gamma_1 n_1+\Gamma_2 T_{\perp1}]$을 풀고 $\Phi=\Gamma_1\phi$를 만든다. [`gyroPade0/1/2`](https://bout-dev.readthedocs.io/en/stable/_breathe_autogen/file/gyro__average_8hxx.html)의 자이로반경 평균 및 경계 플래그를 확인한다. $\Gamma_0$에 대한 Padé 선택과 준중성식의 $T_{\perp1}$ 해석은 프로젝트의 명시적 가정이다.
4. **평행 닫힘 두 가지** — 두 열유속 입력은 $T_{\parallel1}$과 $T_{\perp1}+\Gamma_2\phi$다. 각각 $2\sqrt{2/\pi}$와 $\sqrt{2/\pi}$에 $n_0\sqrt{T_0}$를 곱한다. Fourier는 $-i\,\mathrm{sgn}(k_\parallel)$를 적용하고 0에서는 0으로 둔다. $e^{i(m\theta-n\zeta)}$ 관례의 원형 근사에서 $ak_\parallel=(a/R)(m/q-n)$이다. 정렬 좌표의 위상 이동을 제거한 뒤 FFT하고 그 이동분을 파수에 다시 반영한다. 비Fourier는 아래의 수정 Helmholtz 합으로 같은 연산자를 근사한다.
5. **토로이달 닫힘** — 두 실행에서 같은 구현을 유지한다. $\nu_j\lvert\omega_d\rvert=a_j\lvert\omega_d\rvert+b_j i\omega_d$로 분리한다. [Beer–Hammett 원 논문](https://doi.org/10.1063/1.871538)과 [계수표](https://bout.llnl.gov/sites/bout/files/2018-08-16_Zhu.pdf#page=7)를 참조한다. $a=(1.232,-0.912,-1.164,0.478,0.515)$, $b_j$의 열은 $(0.437,0.362,0.294,-1.926,-0.958)$이다. 분해 후 속도와 두 온도에 작용하는 절댓값 연산을 각각 한 번씩 재사용한다. [Dimits 외, 2013 워크숍](https://bout.llnl.gov/sites/bout/files/Dimits_BOUT_Wkshp_9_13_v2.pdf)의 드리프트 방향 미분 제곱을 포함한 수정 수직 풀이기가 필요하다. 평행 풀이기를 그대로 쓰거나 각 격자점에서 복소수의 크기를 취하면 이 연산자를 구현할 수 없다.

### 비Fourier 근사에서 빠진 길이 척도

SNU 38쪽의 $\alpha=5$, $\beta=1.04$, $j=0,\dots,7$은 **8항**이다. 정규화된 평행 방향 미분을 $D_\parallel$로 쓰고 $\kappa_j=k_0\alpha^j$로 두면 각 입력 $u$에 대해

$$
(\kappa_j^2-D_\parallel^2)h_j=-\beta\kappa_j D_\parallel u,\qquad H u\approx\sum_{j=0}^7 h_j .
$$

[`InvertPar`](https://bout-dev.readthedocs.io/en/stable/_breathe_autogen/file/invert__parderiv_8hxx.html)는 이 형태의 후보이다. [Dimits 외의 SMHS 방법](https://doi.org/10.1063/1.4876617)에서 $k_0$는 근사가 유효한 파수 구간을 옮긴다. 38쪽에는 차원 복원에 필요한 기준값이 없으므로 $ak_0=1$로 단정할 수 없다. 원본을 구하지 못하면 관측할 비영 파수 범위를 먼저 고정하고 평면파 응답 오차를 기록한다. 드리프트 쪽의 항 수와 기준 파수는 별도로 정해야 한다. 예산은 드리프트도 8항인 경우다.

## 실행 승인을 받은 뒤의 판정 순서

- 독립적으로 단일 조화파의 평행 미분 부호와 영점, $b\to0$에서 $\tau\phi=(T_0/n_0)n_1$, 두 온도가 0일 때의 토로이달 온도 항, 일정한 드리프트 속도에서의 절댓값 응답을 확인한다. [문서](../../docs/3+1.typ) 4쪽의 드리프트 부호 주의사항을 적용한다. $n=15$에서 입력 진폭과 난수 시드를 바꾸고 원래 모드로 수렴하는지 본다.
- $A(\bar t)=\sqrt{\int J\lvert\phi_n\rvert^2\,dx\,dy}$의 로그 기울기로 성장률을 구한다. 에너지 로그를 쓰면 기울기를 2로 나눈다. 초기 과도 구간을 제외하고 두 연속 구간의 기울기와 위상 주파수, 모드 구조를 함께 저장한다. 저성장점에서 충분한 지수 성장 구간이 확보되지 않으면 미수렴으로 남긴다.
- 임시 수렴 기준은 측정 구간 변경, 시간 간격 절반, 격자 세분화에서 각각 $\Delta(\gamma L_n/v_{ti})$의 절댓값이 0.001 이하인 경우다. 수렴 오차와 문헌 차이는 별개로 보고한다. 불일치가 남아도 점성이나 닫힘을 목표 성장률에 맞춰 조절하지 않는다.
- 두 곡선 각각에서 파수별 편차, 최댓값과 위치, 평균제곱근오차를 낸다. $n$별 실제 파수와 그림 표시 위치를 동시에 보존하고 양 끝 외삽을 피한다. [프로젝트의 기존 비교](../../benchmarks/compare_beer_spectrum.py)의 `local`과 `spectral`은 드리프트 절댓값의 처리 방식이다. 그림의 Fourier·비Fourier 구분은 **평행 열유속** 처리 방식이므로 두 축을 따로 기록한다.
