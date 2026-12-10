import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

# =======================================================
# 1. PARAMÈTRES ET CHARGEMENT DES FICHIERS
# =======================================================
# Mettre une valeur (ex: 0.11) pour afficher le seuil GAIc, ou None pour désactiver
GAIc = 0.11

# Fichier de correspondance t -> Date
df_dates = pd.read_csv("inputs_fspmwheat\LUBBAC_H_24_25_capteurs.csv")
df_dates["Date_parsed"] = pd.to_datetime(df_dates["Date"], format="%d/%m/%Y", dayfirst=True)
t_to_date = dict(zip(df_dates["t"], df_dates["Date_parsed"].dt.strftime("%d/%m")))

# Dictionnaire des simulations à comparer
csv_files = {
  "Wheat": r"C:\Users\agrumel\Documents\Data\Simul LUBBAC\Wheat_LUBBAC_AdelChapitre_vf\wheat\tiller_in_window_evolution.csv",
  "WheatLuz": r"C:\Users\agrumel\Documents\Data\Simul LUBBAC\WheatLuz_LUBBAC_AdelChapitre\wheat\tiller_in_window_evolution.csv"

}

csv_files = {
        "Wh_Er" : r"C:\Users\agrumel\Documents\Data\Sorties GxGxM\1_GAIc0.11_autoreg0\wheat\tiller_in_window_evolution.csv",
        "Wh_Pr" : r"C:\Users\agrumel\Documents\Data\Sorties GxGxM\21_GAIc0.11_autoreg0\wheat\tiller_in_window_evolution.csv",
        "Wh_Er_REG" : r"C:\Users\agrumel\Documents\Data\Sorties GxGxM\2_GAIc0.11_autoreg0\wheat\tiller_in_window_evolution.csv",
        "Wh_Pr_REG" : r"C:\Users\agrumel\Documents\Data\Sorties GxGxM\22_GAIc0.11_autoreg0\wheat\tiller_in_window_evolution.csv",
        "Wh_Er_AuREG" : r"C:\Users\agrumel\Documents\Data\Sorties GxGxM\2_GAIc0.11_autoreg1\wheat\tiller_in_window_evolution.csv",
        "Wh_Pr_AuREG" : r"C:\Users\agrumel\Documents\Data\Sorties GxGxM\22_GAIc0.11_autoreg1\wheat\tiller_in_window_evolution.csv",
        # "bWh_Er" : r"C:\Users\agrumel\Documents\Data\Sorties GxGxM\1_GAIc0.2_autoreg0\wheat\tiller_in_window_evolution.csv",
        # "bWh_Pr" : r"C:\Users\agrumel\Documents\Data\Sorties GxGxM\21_GAIc2.0_autoreg0\wheat\tiller_in_window_evolution.csv",
        # "bWh_Er_REG" : r"C:\Users\agrumel\Documents\Data\Sorties GxGxM\2_GAIc2.0_autoreg0\wheat\tiller_in_window_evolution.csv",
        # "bWh_Pr_REG" : r"C:\Users\agrumel\Documents\Data\Sorties GxGxM\22_GAIc0.2_autoreg0\wheat\tiller_in_window_evolution.csv",
        # "bWh_Er_AuREG" : r"C:\Users\agrumel\Documents\Data\Sorties GxGxM\2_GAIc0.2_autoreg1\wheat\tiller_in_window_evolution.csv",
        # "bWh_Pr_AuREG" : r"C:\Users\agrumel\Documents\Data\Sorties GxGxM\22_GAIc0.2_autoreg1\wheat\tiller_in_window_evolution.csv",
    }



dfs = {name: pd.read_csv(path, sep=",") for name, path in csv_files.items()}

# Liste ordonnée des talles présentes
all_tillers = sorted(
    list(set(col for df in dfs.values() for col in df.columns if col.startswith("T"))),
    key=lambda x: int(x[1:]) if x[1:].isdigit() else x,
)

# =======================================================
# 2. BORNES TEMPORELLES DES FENÊTRES (ZOOM SUR X)
# =======================================================
window_t_min, window_t_max = np.inf, -np.inf
for df in dfs.values():
    present_tillers = [t for t in all_tillers if t in df.columns]
    if present_tillers:
        in_any_window = df[present_tillers].fillna(False).astype(bool).any(axis=1)
        if in_any_window.any():
            window_t_min = min(window_t_min, df.loc[in_any_window, "t"].min())
            window_t_max = max(window_t_max, df.loc[in_any_window, "t"].max())

margin_x = 0.04 * (window_t_max - window_t_min)
x_min, x_max = window_t_min - margin_x, window_t_max + margin_x

# =======================================================
# 3. TABLEAU DE SYNTHÈSE + INTERCEPTIONS GAIc
# =======================================================
summary_data = []
gaic_crossings = {}  # {sim_name: t_cross}

for sim_name, df in dfs.items():
    row_data = {"Simulation": sim_name}

    for tiller in all_tillers:
        if tiller in df.columns:
            active_t = df[df[tiller].fillna(False).astype(bool)]["t"]
            if not active_t.empty:
                d_start = t_to_date.get(int(active_t.min()), f"t={int(active_t.min())}")
                d_end = t_to_date.get(int(active_t.max()), f"t={int(active_t.max())}")
                row_data[tiller] = f"{d_start} - {d_end}"
            else:
                row_data[tiller] = "-"
        else:
            row_data[tiller] = "-"

    # Calcul du point d'interception entre GAIp et GAIc (interpolation linéaire)
    if GAIc is not None and "GAIp" in df.columns:
        df_valid = df.dropna(subset=["GAIp"]).sort_values("t").reset_index(drop=True)
        above = df_valid[df_valid["GAIp"] >= GAIc]
        if not above.empty:
            idx = above.index[0]
            if idx > 0 and df_valid.loc[idx - 1, "GAIp"] < GAIc:
                t1, y1 = df_valid.loc[idx - 1, ["t", "GAIp"]]
                t2, y2 = df_valid.loc[idx, ["t", "GAIp"]]
                t_cross = t1 + (GAIc - y1) * (t2 - t1) / (y2 - y1)
            else:
                t_cross = df_valid.loc[idx, "t"]
            gaic_crossings[sim_name] = t_cross
            row_data[f"GAIp ≥ {GAIc}"] = t_to_date.get(int(round(t_cross)), f"t={int(round(t_cross))}")
        else:
            row_data[f"GAIp ≥ {GAIc}"] = "Non atteint"

    summary_data.append(row_data)

df_summary = pd.DataFrame(summary_data)

# =======================================================
# 4. CONSTRUCTION DE LA FIGURE (2 GRAPHIQUES + TABLEAU)
# =======================================================
colors = plt.get_cmap("tab10").colors
fig = plt.figure(figsize=(11, 8.5))

# GridSpec imbriqué : rapproche les deux graphiques tout en laissant de la place au tableau
outer_gs = fig.add_gridspec(2, 1, height_ratios=[3.6, 0.9], hspace=0.28)
plots_gs = outer_gs[0].subgridspec(2, 1, height_ratios=[1.3, 2.3], hspace=0.08)

ax_gaip = fig.add_subplot(plots_gs[0])
ax_tillers = fig.add_subplot(plots_gs[1], sharex=ax_gaip)
ax_table = fig.add_subplot(outer_gs[1])

num_sims = len(dfs)
offset = 0.8 / num_sims
gaip_in_range = []  # Valeurs de GAIp visibles dans la plage des fenêtres

for s_idx, (sim_name, df) in enumerate(dfs.items()):
    c = colors[s_idx % len(colors)]

    # -- A. Courbe GAIp --
    if "GAIp" in df.columns:
        ax_gaip.plot(df["t"], df["GAIp"], label=sim_name, color=c, lw=2)
        sub_gaip = df.loc[(df["t"] >= x_min) & (df["t"] <= x_max), "GAIp"].dropna()
        gaip_in_range.extend(sub_gaip.tolist())

        # Mise en avant de l'interception avec GAIc
        if sim_name in gaic_crossings:
            t_cross = gaic_crossings[sim_name]
            date_cross = t_to_date.get(int(round(t_cross)), f"t={int(round(t_cross))}")

            # Marqueur et étiquette de date sur GAIp
            ax_gaip.scatter([t_cross], [GAIc], color=c, edgecolor="black", s=70, zorder=5)
            ax_gaip.annotate(
                date_cross,
                xy=(t_cross, GAIc),
                xytext=(0, 10),
                textcoords="offset points",
                ha="center",
                fontsize=8.5,
                fontweight="bold",
                color=c,
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=c, alpha=0.85),
            )

            # Barres verticales pointillées sur les DEUX graphiques
            ax_gaip.axvline(t_cross, color=c, linestyle="--", lw=1.3, alpha=0.8)
            ax_tillers.axvline(t_cross, color=c, linestyle="--", lw=1.5, alpha=0.85, zorder=1)

    # -- B. Fenêtres des talles --
    for t_idx, tiller in enumerate(all_tillers):
        if tiller not in df.columns:
            continue
        y_pos = t_idx + (s_idx - (num_sims - 1) / 2.0) * offset
        y_series = df[tiller].fillna(False).astype(bool).map({True: y_pos, False: np.nan})

        ax_tillers.plot(
            df["t"], y_series, color=c, linewidth=10,
            solid_capstyle="butt", label=sim_name if t_idx == 0 else "", zorder=3,
        )

# Ligne horizontale GAIc
if GAIc is not None:
    ax_gaip.axhline(GAIc, color="black", linestyle=":", lw=1.5, alpha=0.8, label=f"GAIc = {GAIc}")
    gaip_in_range.append(GAIc)

# =======================================================
# 5. CENTRAGE, ÉCHELLE ET FINITIONS
# =======================================================
# Centrage sur X (partagé entre les deux graphiques)
if np.isfinite(x_min) and np.isfinite(x_max):
    ax_tillers.set_xlim(x_min, x_max)

# Mise à l'échelle Y de GAIp strictement sur la plage visible
if gaip_in_range:
    y_min, y_max = min(gaip_in_range), max(gaip_in_range)
    margin_y = 0.12 * (y_max - y_min) if y_max > y_min else 0.01
    ax_gaip.set_ylim(max(0, y_min - margin_y * 0.5), y_max + margin_y)

ax_gaip.tick_params(labelbottom=False)  # Évite la répétition des dates entre les deux panneaux
ax_gaip.grid(True, linestyle="--", alpha=0.35)
ax_gaip.set_ylabel("GAIp")
ax_gaip.legend(loc="upper left", frameon=True)

for t_idx in range(len(all_tillers) - 1):
    ax_tillers.axhline(t_idx + 0.5, color="gray", linestyle=":", alpha=0.3)

ax_tillers.set_yticks(range(len(all_tillers)))
ax_tillers.set_yticklabels(all_tillers)
ax_tillers.set_ylabel("Tillers")
ax_tillers.set_xlabel("Date (jj/mm)")
ax_tillers.grid(True, linestyle="--", alpha=0.35, axis="x")

def format_date(x, pos):
    return t_to_date.get(int(round(x)), "")

ax_tillers.xaxis.set_major_formatter(ticker.FuncFormatter(format_date))
plt.setp(ax_tillers.xaxis.get_majorticklabels(), rotation=45, ha="right")
ax_tillers.legend(loc="upper left", frameon=True)

# Tableau de synthèse
ax_table.axis("off")
table = ax_table.table(
    cellText=df_summary.values,
    colLabels=df_summary.columns,
    cellLoc="center",
    loc="center",
    colColours=["#f2f2f2"] * len(df_summary.columns),
)
table.auto_set_font_size(False)
table.set_fontsize(9.5)
table.scale(1, 1.6)

plt.savefig("plot_gaic_final.png", dpi=300, bbox_inches="tight")
plt.show()