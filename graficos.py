"""Graficos e animacao dos resultados do ale1d (alpha=1 vs alpha=0)."""
import glob, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

GAMA, L0, RHO0, P0, UP, TF = 1.4, 1.0, 1.2, 1.0e5, -100.0, 0.002
c1 = np.sqrt(GAMA * P0 / RHO0)
a = (GAMA + 1) * abs(UP) / (2 * c1)
Ms = 0.5 * (a + np.sqrt(a * a + 4))
Ws = Ms * c1
P2 = P0 * (1 + 2 * GAMA / (GAMA + 1) * (Ms**2 - 1))
R2 = RHO0 * (GAMA + 1) * Ms**2 / ((GAMA - 1) * Ms**2 + 2)

CASOS = [("run_a1.0", r"ALE $\alpha=1$ (malha uniforme)", "#1f6fd1"),
         ("run_a0.0", r"Lagrangeano $\alpha=0$", "#e0602a")]


def ler_quadro(fn):
    txt = open(fn).read().split("\n\n\n")
    cel = np.loadtxt(txt[0].splitlines()[1:])
    nos = np.loadtxt(txt[1].splitlines()[1:])
    return cel, nos


def carregar(d):
    qs = [ler_quadro(f) for f in sorted(glob.glob(f"{d}/saida/quadro_*.dat"))]
    ts = np.array([q[0][0, 5] for q in qs])
    malha = np.loadtxt(f"{d}/saida/malha.dat")
    return qs, ts, malha


dados = [carregar(d) for d, _, _ in CASOS]


def exata(t):
    xs, xp = L0 - Ws * t, L0 + UP * t
    x = np.array([0, xs, xs, xp])
    return x, [P0, P0, P2, P2], [RHO0, RHO0, R2, R2], [0, 0, UP, UP], xs, xp


def desenhar(fig, T, titulo=True):
    fig.clf()
    gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 0.55], hspace=0.45, wspace=0.18,
                          left=0.06, right=0.98, top=0.88, bottom=0.07)
    axp, axr = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    axu, axm = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])
    axn = fig.add_subplot(gs[2, :])
    xe, pe, re, ue, xs, xp = exata(T)
    for ax, y, nome, col, esc in [(axp, pe, "Pressão [kPa]", 3, 1e-3),
                                  (axr, re, "Densidade [kg/m³]", 1, 1),
                                  (axu, ue, "Velocidade [m/s]", 2, 1)]:
        ax.plot(xe, np.array(y) * esc, "k--", lw=1.2, label="Solução exata")
        for (d, rot, cor), (qs, ts, _) in zip(CASOS, dados):
            cel, _ = qs[int(np.argmin(abs(ts - T)))]
            ax.plot(cel[:, 0], cel[:, col] * esc, "o-", ms=2.5, lw=1.3, color=cor, label=rot)
        ax.axvspan(xp, L0, color="0.88")
        ax.set_xlim(0, L0); ax.set_title(nome, fontsize=11, loc="left")
        ax.grid(alpha=0.3)
    axp.set_ylim(90, 165); axr.set_ylim(1.1, 1.7); axu.set_ylim(-125, 15)
    axp.legend(fontsize=8, loc="upper left")
    # energia interna
    for (d, rot, cor), (qs, ts, _) in zip(CASOS, dados):
        cel, _ = qs[int(np.argmin(abs(ts - T)))]
        axm.plot(cel[:, 0], cel[:, 4] / 1e3, "o-", ms=2.5, lw=1.3, color=cor)
    axm.axvspan(xp, L0, color="0.88"); axm.set_xlim(0, L0); axm.grid(alpha=0.3)
    axm.set_ylim(200, 240); axm.set_title("Energia interna específica [kJ/kg]", fontsize=11, loc="left")
    # malhas
    for k, ((d, rot, cor), (qs, ts, _)) in enumerate(zip(CASOS, dados)):
        _, nos = qs[int(np.argmin(abs(ts - T)))]
        axn.vlines(nos[:, 0], k - 0.35, k + 0.35, color=cor, lw=1.2)
    axn.axvline(xs, color="k", ls="--", lw=1)
    axn.axvspan(xp, L0, color="0.88")
    axn.set_yticks([0, 1]); axn.set_yticklabels([r"$\alpha=1$", r"$\alpha=0$"])
    axn.set_xlim(0, L0); axn.set_ylim(-0.6, 1.6); axn.set_xlabel("x [m]")
    axn.set_title("Posição dos nós da malha (tracejado = choque exato, cinza = atrás do pistão)",
                  fontsize=11, loc="left")
    if titulo:
        fig.suptitle(f"Pistão a {UP:.0f} m/s comprimindo ar — t = {T*1e3:.3f} ms",
                     fontsize=15, fontweight="bold")


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "quadros_anim"
    os.makedirs(out, exist_ok=True)
    fig = plt.figure(figsize=(12.8, 7.2), dpi=100)
    NF = 250
    for k in range(NF):
        desenhar(fig, TF * k / (NF - 1))
        fig.savefig(f"{out}/f{k:04d}.png")
    # perfis finais em alta resolucao
    desenhar(fig, TF)
    fig.savefig("perfis_finais.png", dpi=150)
    # diagrama x-t das trajetorias dos nos
    fig2, axs = plt.subplots(1, 2, figsize=(12.8, 6), sharey=True)
    tt = np.linspace(0, TF, 50)
    for ax, (d, rot, cor), (_, _, malha) in zip(axs, CASOS, dados):
        ax.plot(malha[:, 1:], malha[:, 0] * 1e3, color=cor, lw=0.7)
        ax.plot(L0 - Ws * tt, tt * 1e3, "k--", lw=1.5, label=f"choque exato ({Ws:.0f} m/s)")
        ax.set_title(rot, fontsize=13); ax.set_xlabel("x [m]"); ax.set_xlim(0, L0)
        ax.legend(loc="upper left")
    axs[0].set_ylabel("t [ms]")
    fig2.suptitle("Trajetórias dos nós da malha (diagrama x–t)", fontsize=15, fontweight="bold")
    fig2.tight_layout()
    fig2.savefig("diagrama_xt.png", dpi=150)
