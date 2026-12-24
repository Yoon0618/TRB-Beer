"""Regenerate the convergence figures from track_modes.py's CSV."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib import font_manager
import numpy as np


NAVY, TEAL, RED, GREY = "#153955", "#027d75", "#bc4e29", "#607484"
plt.rcParams.update({
    "font.family": ["Malgun Gothic", "Noto Sans CJK KR", "DejaVu Sans"],
    "axes.unicode_minus": False, "axes.spines.top": False, "axes.spines.right": False,
    "axes.spines.left": False, "axes.edgecolor": "#b9c6cf",
    "text.color": NAVY, "axes.labelcolor": NAVY,
    "xtick.color": GREY, "ytick.color": GREY, "font.size": 10,
})
available = {font.name for font in font_manager.fontManager.ttflist}
plt.rcParams["font.family"] = [f for f in plt.rcParams["font.family"] if f in available]


def points(rows, n, paths, key):
    chosen = [r for r in rows if int(r["n"]) == n and r["path"] in paths]
    chosen.sort(key=lambda r: float(r[key]))
    return {k: np.array([float(r[k]) for r in chosen]) for k in chosen[0] if k != "path"}


def style(ax, title, xlabel):
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#e2e9ee", lw=.8)
    ax.tick_params(length=0, pad=5)
    ax.set_title(title, loc="left", fontsize=12, weight="bold", pad=13)
    ax.set_ylabel(r"$\gamma L_n/v_{ti}$", fontsize=11)
    ax.set_xlabel(xlabel, labelpad=6)


def focus(rows, out):
    fig = plt.figure(figsize=(11.0,7.35),dpi=142)
    fig.text(.055,.937, "폭을 바꾸면 가장 빠르게 자라는 모드가 바뀝니다", fontsize=19, weight="bold")
    fig.text(.055,.883, "n = 15    /    각 곡선은 다른 조건을 고정한 채 한 변수만 바꾼 결과입니다.", color=GREY, fontsize=11)
    ax = fig.add_axes([.085,.53,.86,.285])
    style(ax, "", r"초기 Hermite 폭  $w_0/\rho_*$")
    low = points(rows,15,["w-","w+","ref"],"width")
    hi = points(rows,15,["w21-","w21+","ref21"],"width")
    ax.axhline(0,c="#899eaa",lw=1)
    ax.axvline(3.5,c="#adc2d0",lw=1,ls=":")
    ax.plot(low["width"],low["gamma_lead"],"o--",label="11개  최대 성장률",color=NAVY,ms=4.5,lw=1.8)
    ax.plot(low["width"],low["gamma_track"],"o-",label="11개  추적 모드",color=RED,ms=4,lw=2.1)
    ax.plot(hi["width"],hi["gamma_track"],"s-",label="21개  추적 모드",color=TEAL,ms=4,lw=1.7)
    ax.set(xlim=(1.96,5.04),ylim=(-.09,.118),yticks=[-.08,-.04,0,.04,.08])
    ax.legend(frameon=False, loc="lower left", ncol=1, fontsize=9, handlelength=3)
    ax.annotate("기준 폭 3.5",xy=(3.5,.08),xytext=(3.22,.004),color=GREY,
                arrowprops=dict(arrowstyle="-",color="#8ea2af"))
    ax.annotate("감쇠로 전환",xy=(4.27,.0),xytext=(4.42,.018),color=RED,
                arrowprops=dict(arrowstyle="-",color=RED))
    left = fig.add_axes([.085,.132,.387,.26])
    style(left, "기저 수에 따른 변화", r"$N_p$   (초기 폭 3.5)")
    a = points(rows,15,["ref","p-","p+"],"p")
    left.axvspan(24,29.4, color="#edf6f4")
    left.plot(a["p"],a["gamma_lead"],"o--",c=NAVY,ms=4,lw=1.6)
    left.plot(a["p"], a["gamma_track"],"o-",c=RED,ms=3.5,lw=1.7)
    left.set(xlim=(6.6,29.4),xticks=[7,11,15,19,23,27,29],ylim=(.068,.103))
    right = fig.add_axes([.575,.132,.37,.26])
    style(right, "경계를 한쪽씩 바꾼 결과", r"기준 범위에서 늘린 $m$ 개수  (음수는 제거)")
    for name, key, label, color in (("lower","low","낮은 m",RED),("upper","high","높은 m",TEAL)):
        b = points(rows,15,["ref",name+"-",name+"+"],key)
        right.plot(b[key],b["gamma_track"],"o-",ms=4,c=color,lw=1.8,label=label)
    right.set(xticks=range(-3,4),ylim=(.087,.103))
    right.legend(frameon=False,loc="upper right")
    fig.text(.055,.018,"기준은 기저 11개, 폭 3.5, m = 15…39입니다. 21개 폭 검사에서는 같은 폭의 21개 기준 모드에서 출발했습니다.",fontsize=9,color=GREY)
    fig.savefig(out/"tracked-n15.png")
    plt.close(fig)


def orders(rows,out):
    fig, axes = plt.subplots(2,2,figsize=(11,7.25),dpi=142)
    fig.subplots_adjust(left=.092,right=.965,top=.79,bottom=.135,wspace=.24,hspace=.52)
    fig.text(.05,.933,"기저 수를 늘릴 때 고유모드가 이어지는 구간",fontsize=18,weight="bold")
    legend = [Line2D([],[],color=c,marker=m,ls=s,lw=1.7,ms=5,label=t)
              for c,m,s,t in [(NAVY,"o","--","최대 또는 탐색 후보 중 최대"),
                               (RED,"o","-","11개에서 출발"),(TEAL,"s",":","29개에서 역추적")]]
    fig.legend(handles=legend,frameon=False,ncol=3,loc="upper left",bbox_to_anchor=(.043,.9))
    for ax,n in zip(axes.ravel(), [5,15,24,28]):
        style(ax,f"n = {n}",r"$N_p$")
        seq = points(rows,n,["p-","ref","p+"],"p")
        rev = points(rows,n,["reverse","reverse-ref"],"p")
        if n>=24:
            ax.axvspan(15.5,29.4,color="#edf2f6")
        ax.plot(seq["p"],seq["gamma_lead"],"o--",color=NAVY,ms=4.8,lw=1.5)
        for s,mark,col in [(seq,"o-",RED),(rev,"s:",TEAL)]:
            g = np.where(s["confirmed"]==1,s["gamma_track"],np.nan)
            ax.plot(s["p"],g,mark,color=col,ms=4,lw=1.9,mfc="white" if col==TEAL else col)
        ax.set(xlim=(6.6,29.4),xticks=[7,11,15,19,23,27,29])
        if ax.get_ylim()[0] < 0: ax.axhline(0,color="#8da1ad",lw=.9)
    fig.text(.048,.041,"음영 구간은 주파수 창 탐색입니다. 추적선은 연결이 불확실한 지점에서 멈추며, 점이 겹치면 성장률도 같습니다.",fontsize=10,color=GREY)
    fig.savefig(out/"tracked-order.png")
    plt.close(fig)


def profiles(rows, folder, out):
    """Compare normalized poloidal-harmonic and radial power at three widths."""
    from track_modes import Case, load, bases
    fig, axs = plt.subplots(2, 3, figsize=(11, 6.2), dpi=142, sharey="row")
    fig.subplots_adjust(left=.08, right=.97, top=.75, bottom=.17, wspace=.11, hspace=.44)
    fig.text(.05,.927,"폭을 늘리면서 추적 모드가 낮은 m 쪽으로 이동합니다",fontsize=17,weight="bold")
    fig.text(.05,.865,"n = 15   /   기저 11개      두 모드의 전체 전위 제곱 적분을 각각 1로 맞췄습니다.",fontsize=10,color=GREY)
    r = np.linspace(1/1536, 1., 1536)
    for col, width in enumerate([3.5,4.,4.5]):
        row = next(z for z in rows if int(z["n"])==15 and z["path"] in ("ref","w+")
                   and float(z["width"])==width)
        d = load(folder, Case(15, width=width))
        ws = bases(d,r)
        top, bot = axs[:,col]
        for k,color,fmt,label in [(0, NAVY, "--", "최대 성장률 모드"),
                                  (int(row["rank_in_kept"])-1, RED, "-", "기준에서 추적한 모드")]:
            phi = d["phi"][:,k]
            a = (phi/np.linalg.norm(phi)).reshape(len(ws),-1)
            radial = np.array([v@w for v,w in zip(a,ws,strict=True)])
            density = r*np.sum(abs(radial)**2,axis=0)
            np.testing.assert_allclose(np.trapezoid(density,r), 1., atol=2.e-7)
            top.plot(r,density,fmt,color=color,lw=2,label=label)
            bot.plot(d["m"],np.sum(abs(a)**2,axis=1),fmt,marker="o",ms=3,color=color,lw=1.8)
        top.set_title(f"초기 폭 {width:.1f}",weight="bold")
        top.set(xlim=(0,1),xlabel=r"$r/a$")
        bot.set(xlim=(14.4,39.6),xticks=[15,20,25,30,35,39],xlabel=r"$m$")
        for ax in (top,bot):
            ax.grid(axis="y",color="#e2e9ee")
            ax.set_axisbelow(True)
            ax.tick_params(length=0,pad=5)
    for group in axs:
        ymax = max(max(line.get_ydata()) for ax in group for line in ax.lines)
        group[0].set_ylim(0, 1.08*ymax)
    axs[0,0].set_ylabel("반경별 전위 제곱 밀도")
    axs[1,0].set_ylabel("각 m의 비율")
    fig.legend(*axs[0,0].get_legend_handles_labels(),loc="upper right",
               bbox_to_anchor=(.97,.916),frameon=False)
    fig.text(.05,.042,"폭 3.5에서는 두 곡선이 겹칩니다. 폭 4.5에서 추적한 모드의 m = 15 성분은 전체의 34.2%입니다.",fontsize=10,color=GREY)
    fig.savefig(out/"tracked-structure.png")
    plt.close(fig)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("--checkpoints", type=Path, help="also plot reconstructed mode profiles")
    args = parser.parse_args()
    with args.csv.open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    focus(rows,args.csv.parent)
    orders(rows,args.csv.parent)
    if args.checkpoints:
        profiles(rows, args.checkpoints, args.csv.parent)
