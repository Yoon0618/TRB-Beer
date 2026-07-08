import numpy as np
import matplotlib.pyplot as plt

# 아주 간단한 비선형 퍼텐셜에서의 운동방정식을 leap-frog 방법으로 풀어보자.

# nonlinear force
# https://www.desmos.com/calculator/l4zvh7eadx
def force(x, param):
    c = param["c"]
    f = param["f"]
    g = param["g"]
    return - c*x + 3*f*x**2 + 4*g*x**3

def potential(x, param):
    c = param["c"]
    f = param["f"]
    g = param["g"]
    return 0.5*c*x**2 - f*x**3 - g*x**4

def LF(param):
    T = param["T"]
    dt = param["dt"]
    N = round(T/dt)

    t = np.linspace(0, T, N)
    x = np.zeros((N)) # x[0 1 2 3 4 ... N]
    v = np.zeros_like(x) # v[0.5 1.5 2.5 3.5 ... N+0.5]
    
    x[0] = param["x0"]
    a0 = force(x[0], param)
    print(f"a0={a0}")
    v[0] = param["v0"] + 0.5*dt*force(x[0], param)
    
    for i in range(1,N):
        x[i] = x[i-1] + dt * v[i-1]
        v[i] = v[i-1] + dt * force(x[i], param) / param["m"]

        if abs(x[i]) > 100 or abs(v[i]) > 100:
            x[i] = 0
            v[i] = 0
            break

    v_n = v - 0.5*dt*force(x, param)
    return t, x, v, v_n

# def plot(t, x, v, param):
#     plt.plot(t, x, label="position")
#     t_half = t + 0.5 * param["dt"]
#     plt.plot(t_half, v, label="velocity")
#     plt.legend()
#     plt.grid()
#     plt.show()

def plot(t, x, v, v_n, param):
    # 퍼텐셜 형상 플랏
    x_span = max(np.max(np.abs(x)), abs(param["x0"]), 1.0)
    x_grid = np.linspace(-1.2 * x_span, 1.2 * x_span, 500)
    t_half = t + 0.5 * param["dt"]
    energy = 0.5 * param["m"] * v_n**2 + potential(x, param)

    fig, ax = plt.subplots(2, 2, figsize=(12, 8), constrained_layout=True)
    fig.suptitle("Leap-frog simulation")

    ax[0, 0].plot(x_grid, potential(x_grid, param), label="U(x)")
    ax[0, 0].scatter(x[0], potential(x[0], param), color="tab:red", zorder=3, label="initial")
    ax[0, 0].set_title("Potential shape")
    ax[0, 0].set_xlabel("x")
    ax[0, 0].set_ylabel("U(x)")
    ax[0, 0].grid(True)
    ax[0, 0].legend()

    # 시간에 따른 위치, 속도 플랏
    ax_pos = ax[0, 1]
    ax_vel = ax_pos.twinx()
    pos_line = ax_pos.plot(t, x, color="tab:blue", label="position x(t)")
    vel_line = ax_vel.plot(t, v_n, color="tab:orange", label="velocity v(t)")
    ax_pos.set_title("Position and velocity")
    ax_pos.set_xlabel("time")
    ax_pos.set_ylabel("x", color="tab:blue")
    ax_vel.set_ylabel("v", color="tab:orange")
    ax_pos.tick_params(axis="y", labelcolor="tab:blue")
    ax_vel.tick_params(axis="y", labelcolor="tab:orange")
    ax_pos.grid(True)
    lines = pos_line + vel_line
    ax_pos.legend(lines, [line.get_label() for line in lines])

    # 반스텝 v와 정수스텝 v 비교 플랏
    ax[1, 0].plot(t_half, v, label="half-step v")
    ax[1, 0].plot(t, v_n, "--", label="integer-step v")
    ax[1, 0].set_title("Half-step vs integer-step velocity")
    ax[1, 0].set_xlabel("time")
    ax[1, 0].set_ylabel("v")
    ax[1, 0].grid(True)
    ax[1, 0].legend()

    # 시간에 따른 역학적 에너지 플랏
    ax[1, 1].plot(t, energy, label="mechanical energy")
    ax[1, 1].axhline(energy[0], color="tab:red", linestyle="--", linewidth=1, label="initial energy")
    ax[1, 1].set_title("Mechanical energy")
    ax[1, 1].set_xlabel("time")
    ax[1, 1].set_ylabel("E")
    ax[1, 1].grid(True)
    ax[1, 1].legend()

    plt.show()
    
def main():
    param = {
    "m": 1.0, # kg
    "x0": 1.0, # m
    "v0": 0.0, # m/s

    "T": 20.0, # s
    "dt": 0.1, # s

    "c": 2.0,
    "f": 0.2,
    "g": 0.1,
    }

    t, x, v, v_n = LF(param)

    plot(t, x, v, v_n, param)

if __name__ == "__main__":
    main()
