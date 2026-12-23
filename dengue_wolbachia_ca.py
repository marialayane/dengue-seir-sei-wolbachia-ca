"""
Epidemiologia Computacional - Modelo Híbrido SEIR_H - SEI_V em Autômatos Celulares
Fenômeno: Dinâmica Espacial da Dengue sob Estratégias de Substituição Vetorial por Wolbachia
Requisitos: numpy, matplotlib (pip install numpy matplotlib)
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

# Semente para reprodutibilidade científica
np.random.seed(42)

# =====================================================================
# 1. PARÂMETROS EPIDEMIOLÓGICOS DA DENGUE E WOLBACHIA (Literatura)
# =====================================================================
BETA_HV = 0.35      # Taxa de transmissão Vetor -> Humano (por dia)
BETA_VH = 0.35      # Taxa de transmissão Humano -> Vetor (por dia)
SIGMA_H = 1 / 5.0   # Taxa de incubação intrínseca humana (~5 dias)
GAMMA_H = 1 / 7.0   # Taxa de recuperação humana (~7 dias)
SIGMA_V = 1 / 8.0   # Taxa de incubação extrínseca no mosquito (~8 dias)
MU_V    = 1 / 14.0  # Taxa de mortalidade natural do Aedes aegypti (~14 dias)
PHI_W   = 0.80      # Redução da competência vetorial pela bactéria Wolbachia (80%)

DAYS = 120          # Horizonte de simulação (dias)
DT   = 0.1          # Passo de integração das EDOs (Euler/RK)
GRID_SIZE = 60      # Dimensão da grade urbana 2D (60x60 = 3600 células)

# Estados do Autômato Celular (Camada Humana)
S_STATE, E_STATE, I_STATE, R_STATE = 0, 1, 2, 3


# =====================================================================
# 2. MODELO DE CAMPO MÉDIO ACOPLADO (EDOs: SEIR_H - SEI_V)
# =====================================================================
def run_ode_model(wolbachia_coverage=0.0):
    steps = int(DAYS / DT)
    t = np.linspace(0, DAYS, steps)

    # Condições iniciais normalizadas (Frações populacionais)
    Sh, Eh, Ih, Rh = np.zeros(steps), np.zeros(steps), np.zeros(steps), np.zeros(steps)
    Sv, Ev, Iv     = np.zeros(steps), np.zeros(steps), np.zeros(steps)

    Sh[0], Eh[0], Ih[0], Rh[0] = 0.995, 0.003, 0.002, 0.0
    Sv[0], Ev[0], Iv[0]        = 0.990, 0.005, 0.005

    # Fator de redução de transmissão pela cobertura de Wolbachia
    eff_factor = 1.0 - (PHI_W * wolbachia_coverage)
    beta_hv_eff = BETA_HV * eff_factor
    beta_vh_eff = BETA_VH * eff_factor

    for k in range(steps - 1):
        # Equações para a população humana (SEIR_H)
        dSh = -beta_hv_eff * Sh[k] * Iv[k]
        dEh = (beta_hv_eff * Sh[k] * Iv[k]) - (SIGMA_H * Eh[k])
        dIh = (SIGMA_H * Eh[k]) - (GAMMA_H * Ih[k])
        dRh = GAMMA_H * Ih[k]

        # Equações para a população vetorial (SEI_V com reposição demográfica MU_V)
        dSv = MU_V - (beta_vh_eff * Sv[k] * Ih[k]) - (MU_V * Sv[k])
        dEv = (beta_vh_eff * Sv[k] * Ih[k]) - ((SIGMA_V + MU_V) * Ev[k])
        dIv = (SIGMA_V * Ev[k]) - (MU_V * Iv[k])

        Sh[k+1] = Sh[k] + dSh * DT
        Eh[k+1] = Eh[k] + dEh * DT
        Ih[k+1] = Ih[k] + dIh * DT
        Rh[k+1] = Rh[k] + dRh * DT
        Sv[k+1] = Sv[k] + dSv * DT
        Ev[k+1] = Ev[k] + dEv * DT
        Iv[k+1] = Iv[k] + dIv * DT

    return t, Sh, Eh, Ih, Rh, Sv, Ev, Iv


# =====================================================================
# 3. MODELO ESPACIAL EM AUTÔMATOS CELULARES 2D (Vizinhança de Moore)
# =====================================================================
def build_wolbachia_map(mode="none", N=GRID_SIZE):
    """
    Constrói a matriz espacial de presença de Wolbachia c_W(x,y) in [0, 1].
    Todas as estratégias com intervenção utilizam exatamente 50% de cobertura média.
    """
    w_map = np.zeros((N, N), dtype=float)
    if mode == "none":
        return w_map
    elif mode == "clustered":
        # 50% concentrado na metade direita da cidade (liberação em grande bloco)
        w_map[:, N // 2:] = 1.0
    elif mode == "checkerboard":
        # 50% distribuído em micro-zonas intercaladas (barreira de percolação)
        for r in range(N):
            for c in range(N):
                if ((r // 3) + (c // 3)) % 2 == 0:
                    w_map[r, c] = 1.0
    return w_map


def count_moore_infected(grid, v_inf):
    """Soma a pressão infecciosa (humanos + vetores infectados) na vizinhança de Moore (raio 1)."""
    padded = np.pad( (grid == I_STATE).astype(float) + v_inf, pad_width=1, mode="constant")
    pressure = np.zeros_like(v_inf)
    for dr in (-1, 0, 1):
        for dc in (-1, 0, 1):
            pressure += padded[1 + dr : 1 + dr + GRID_SIZE, 1 + dc : 1 + dc + GRID_SIZE]
    return pressure / 9.0


def run_cellular_automaton(mode="none", seed=42):
    rng = np.random.default_rng(seed)
    N = GRID_SIZE
    grid = np.full((N, N), S_STATE, dtype=int)
    v_inf = np.zeros((N, N), dtype=float)  # Densidade local de vetores infectantes Iv(x,y)
    w_map = build_wolbachia_map(mode, N)

    # Foco inicial da epidemia no centro-oeste e centro da grade
    foci = [(N // 2, N // 4), (N // 2, N // 2), (N // 3, N // 3)]
    for r0, c0 in foci:
        grid[r0-1:r0+2, c0-1:c0+2] = I_STATE
        v_inf[r0-1:r0+2, c0-1:c0+2] = 0.25

    history_I = np.zeros(DAYS)
    history_R = np.zeros(DAYS)
    snapshots = {}

    for day in range(DAYS):
        history_I[day] = np.mean(grid == I_STATE) * 100.0
        history_R[day] = np.mean(grid == R_STATE) * 100.0

        if day in (10, 35, 65, 100):
            snapshots[day] = grid.copy()

        # Pressão infecciosa na vizinhança de Moore
        local_pressure = count_moore_infected(grid, v_inf)

        # Redução local da competência vetorial pela presença de Wolbachia
        local_beta = BETA_HV * (1.0 - PHI_W * w_map)

        # Atualizar camada vetorial local (difusão + infecção + mortalidade)
        human_I_local = (grid == I_STATE).astype(float)
        v_inf = v_inf + (BETA_VH * (1.0 - PHI_W * w_map) * (1.0 - v_inf) * local_pressure) - (MU_V * v_inf)
        v_inf = np.clip(v_inf, 0.0, 1.0)

        # Regras probabilísticas de transição do Autômato Celular Humano
        new_grid = grid.copy()
        rand_mat = rng.random((N, N))

        # 1. Suscetível -> Exposto: P(S -> E) = 1 - exp(-beta_local * pressao_vizinhanca)
        prob_SE = 1.0 - np.exp(-local_beta * local_pressure * 2.2)
        mask_SE = (grid == S_STATE) & (rand_mat < prob_SE)
        new_grid[mask_SE] = E_STATE

        # 2. Exposto -> Infectado: P(E -> I) = SIGMA_H
        mask_EI = (grid == E_STATE) & (rng.random((N, N)) < SIGMA_H)
        new_grid[mask_EI] = I_STATE

        # 3. Infectado -> Recuperado: P(I -> R) = GAMMA_H
        mask_IR = (grid == I_STATE) & (rng.random((N, N)) < GAMMA_H)
        new_grid[mask_IR] = R_STATE

        grid = new_grid

    return history_I, history_R, snapshots, w_map


# =====================================================================
# 4. GERAÇÃO DAS FIGURAS CIENTÍFICAS (Padrão Nature Scientific Reports)
# =====================================================================
if __name__ == "__main__":
    print("Simulando modelo EDO SEIR_H - SEI_V e Autômato Celular 2D...")

    # --- FIGURA 1: Comparação EDOs (0%, 40%, 75% de Wolbachia) ---
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), dpi=300)
    t0, Sh0, Eh0, Ih0, Rh0, Sv0, Ev0, Iv0 = run_ode_model(0.0)
    t1, Sh1, Eh1, Ih1, Rh1, Sv1, Ev1, Iv1 = run_ode_model(0.45)
    t2, Sh2, Eh2, Ih2, Rh2, Sv2, Ev2, Iv2 = run_ode_model(0.75)

    axes[0].plot(t0, Sh0 * 100, label="Suscetíveis ($S_H$)", color="#2b5c8f", lw=2)
    axes[0].plot(t0, Eh0 * 100, label="Expostos ($E_H$)", color="#e68a00", lw=2)
    axes[0].plot(t0, Ih0 * 100, label="Infectados ($I_H$)", color="#d92b2b", lw=2.4)
    axes[0].plot(t0, Rh0 * 100, label="Recuperados ($R_H$)", color="#2e8b57", lw=2)
    axes[0].set_title("a) Dinâmica SEIR Humana (Sem Controle)", fontsize=11, fontweight="bold")
    axes[0].set_xlabel("Tempo (dias)")
    axes[0].set_ylabel("População Humana (%)")
    axes[0].legend(frameon=False, fontsize=9)
    axes[0].grid(alpha=0.25)

    axes[1].plot(t0, Ih0 * 100, label="Sem Wolbachia (0%)", color="#d92b2b", lw=2.2, ls="--")
    axes[1].plot(t1, Ih1 * 100, label="Cobertura Moderada (45%)", color="#e68a00", lw=2.2)
    axes[1].plot(t2, Ih2 * 100, label="Cobertura Alta (75%)", color="#6a3d9a", lw=2.4)
    axes[1].set_title("b) Impacto da Cobertura de Wolbachia em $I_H(t)$", fontsize=11, fontweight="bold")
    axes[1].set_xlabel("Tempo (dias)")
    axes[1].set_ylabel("Humanos Infectados (%)")
    axes[1].legend(frameon=False, fontsize=9)
    axes[1].grid(alpha=0.25)

    plt.tight_layout()
    plt.savefig("fig1_ode_dynamics.png", dpi=300)
    plt.close()

    # --- Simulação dos 3 cenários espaciais no Autômato Celular ---
    I_none, R_none, snap_none, _ = run_cellular_automaton("none")
    I_clus, R_clus, snap_clus, _ = run_cellular_automaton("clustered")
    I_chek, R_chek, snap_chek, _ = run_cellular_automaton("checkerboard")

    # --- FIGURA 2: Snapshots Espaciais do Autômato Celular (Dia 35 e Dia 65) ---
    cmap = ListedColormap(["#e8eef5", "#f59e0b", "#dc2626", "#16a34a"])
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.8), dpi=300)
    titles = [
        "a) Sem Controle (Dia 35)",
        "b) Wolbachia em Bloco Único 50% (Dia 35)",
        "c) Wolbachia Intercalada 50% (Dia 35)"
    ]
    for ax, snap, title in zip(axes, [snap_none[35], snap_clus[35], snap_chek[35]], titles):
        im = ax.imshow(snap, cmap=cmap, vmin=0, vmax=3)
        ax.set_title(title, fontsize=10, fontweight="bold")
        ax.set_xticks([])
        ax.set_yticks([])

    plt.tight_layout()
    plt.savefig("fig2_spatial_snapshots.png", dpi=300)
    plt.close()

    # --- FIGURA 3: Comparação das Curvas Estocásticas no Autômato Celular ---
    fig, ax = plt.subplots(figsize=(7.5, 4.2), dpi=300)
    days_arr = np.arange(DAYS)
    ax.plot(days_arr, I_none, label="Sem Wolbachia (0%)", color="#dc2626", lw=2.2, ls="--")
    ax.plot(days_arr, I_clus, label="Wolbachia em Bloco Concentrado (50%)", color="#f59e0b", lw=2.2)
    ax.plot(days_arr, I_chek, label="Wolbachia Intercalada / Xadrez (50%)", color="#6a3d9a", lw=2.5)
    ax.set_title("Comparação Espacial no Autômato Celular 2D (Mesmo Orçamento = 50%)", fontsize=11, fontweight="bold")
    ax.set_xlabel("Tempo (dias)")
    ax.set_ylabel("Prevalência de Infectados $I_H(t)$ (%)")
    ax.legend(frameon=False, fontsize=9.5)
    ax.grid(alpha=0.25)

    plt.tight_layout()
    plt.savefig("fig3_strategy_comparison.png", dpi=300)
    plt.close()

    print("Concluído! Figuras salvas: fig1_ode_dynamics.png, fig2_spatial_snapshots.png, fig3_strategy_comparison.png")
    print(f"Pico Infectados -> Sem controle: {I_none.max():.1f}% | Bloco 50%: {I_clus.max():.1f}% | Intercalada 50%: {I_chek.max():.1f}%")
    print(f"Ataque Final (R)-> Sem controle: {R_none[-1]:.1f}% | Bloco 50%: {R_clus[-1]:.1f}% | Intercalada 50%: {R_chek[-1]:.1f}%")
