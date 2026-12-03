"""
genera_heatmap_ALL.py

Script unico che sostituisce i 6 script precedenti:
  - Genera_heatmap_COSTOAFF_AFFITTI.py
  - Genera_heatmap_DISOCCUPATI_PENS.py
  - Genera_heatmap_EDIFIVECCHI_CONSERVAZIONE.py
  - Genera_heatmap_REDDITO_COMPONENTI.py
  - Genera_heatmap_RISPARMI_PESOBOLL.py
  - Genera_heatmap_UTENZE_PURCHPOWER.py

La logica di calcolo e disegno (ricalcolo autonomo in Python delle tabelle
incrociate, 4 heatmap per classe energetica, riepilogo, multiples 5x2) e'
identica agli script originali. Cio' che cambiava tra i 6 script (file di
input, colonne/fasce degli assi, etichette, alcune dimensioni delle figure)
e' raccolto nella lista DATASETS: per aggiungere o modificare un'analisi
basta toccare quella lista, non il codice della pipeline.

IMPORTANTE (invariato dagli script originali): le tabelle nei file
"*_PYTHON.xlsx" (generati da genera_tabelle_ALL.py) usano formule Excel vere
(COUNTIFS/SUMIFS), che mostrano un risultato SOLO se Excel/LibreOffice hanno
aperto e ricalcolato il file almeno una volta. Questo script NON dipende da
quelle formule: rilegge i dati grezzi dal foglio "Dati" (valori, non
formule) e ricalcola tutto da zero in Python, con la stessa identica logica
(stesse fasce, stesse condizioni) usata per generare le formule.

UNIFICAZIONE SELF-TEST: negli script originali 3 dataset (COSTOAFF_AFFITTI,
REDDITO_COMPONENTI, RISPARMI_PESOBOLL) verificavano i calcoli contro un
array di valori copiati a mano da Excel; altri 2 (DISOCCUPATI_PENS,
UTENZE_PURCHPOWER) usavano un ricalcolo indipendente (pd.cut + crosstab);
EDIFICIANNO_CONSERVAZIONE usava un controllo generico di coerenza dei
totali. Qui uso SEMPRE il ricalcolo indipendente (pd.cut + crosstab): e'
il piu' generico dei tre (non richiede numeri di riferimento verificati a
mano) ed e' comunque un controllo forte, perche' confronta due strade di
calcolo del tutto separate.

STRUTTURA CARTELLE:
  INPUT_DIR       = cartella con i file "<NOME>_PYTHON.xlsx" generati da
                    genera_tabelle_ALL.py (di norma INPUT_DIR/EXCEL_postPYTHON)
  IMAGES_ROOT     = INPUT_DIR.parent / "IMMAGINI_analisi", con una
                    sottocartella per dataset (stesso "name" della
                    configurazione), cosi' le 6 analisi non si mescolano:

  IMMAGINI_analisi/
    COSTOAFF_AFFITTI/
      riqua/{A4,...,G,totale}/   4 immagini ciascuna
      ristru/{...}/
      totali/{...}/
      riepilogo/                 3 immagini
      multiples/                 3 immagini
    DISOCCUPATI_PENS/
      ...
    EDIFICIANNO_CONSERVAZIONE/
      ...
    REDDITO_COMPONENTI/
      ...
    RISPARMI_PESOBOLL/
      ...
    UTENZE_PURCHPOWER/
      ...
"""

from pathlib import Path
import copy
import textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, LogNorm


# ============================================================
# HELPER: a capo automatico per titoli / etichette lunghe
# ============================================================
def wrap_text(text, width=40):
    """Va a capo automaticamente ogni ~'width' caratteri, cosi' titoli e
    label colorbar lunghi non sbordano fuori dalla figura invece di essere
    tagliati o sovrapposti. Usato per titoli assi, suptitle e label colorbar."""
    if not text:
        return text
    return "\n".join(textwrap.wrap(text, width=width, break_long_words=False))


# ============================================================
# IMPOSTIAMO FONT
# ============================================================
plt.rcParams.update({
    "font.family": "serif",
    "font.sans-serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"],
    "font.size": 12
})

# ============================================================
# CARTELLE
# ============================================================
INPUT_DIR = Path(r"C:\Users\enric\Documents\Università\Magistrale\THESIS\Analisi economica\ANALISI SOCIOECO_RESID_only\EXCEL_postPYTHON")
IMAGES_ROOT = INPUT_DIR.parent / "IMMAGINI_analisi"
IMAGES_ROOT.mkdir(parents=True, exist_ok=True)

CLASSES = ["A4", "A3", "A2", "A1", "B", "C", "D", "E", "F", "G"]
GROUPS = {"RIQUA": "RIQUA", "RISTRU": "RISTRU", "TOTALI": "TOTALI"}
GROUP_FOLDER = {"RIQUA": "riqua", "RISTRU": "ristru", "TOTALI": "totali"}
GROUP_TITLE = {
    "RIQUA": 'Energy retrofits',
    "RISTRU": 'Renovations',
    "TOTALI": 'Renovations and Energy retrofits',
}
MASK_COLOR = "#d9d9d9"
AX_LABEL_CLASS = "Energy class achieved"


# ============================================================
# CONFIGURAZIONE DEI 6 DATASET
# ============================================================
DATASETS = [
    dict(
        name="COSTOAFF_AFFITTI",
        input_file="COSTOAFF_AFFITTI_PYTHON.xlsx",
        col_x="C_AFFITTO", col_y="%FAM AFFITTO",
        ax_label_x="Rent bracket\n(thousands €)", ax_label_y="Share of renter households (%)",
        bins_x=[
            ("0-0.75", [(">=", 0), ("<=", 750)]),
            ("0.75-1.5", [(">", 750), ("<=", 1500)]),
            ("1.5-2.5", [(">", 1500), ("<=", 2500)]),
            ("2.5-3.5", [(">", 2500), ("<=", 3500)]),
            ("3.5-5", [(">", 3500), ("<=", 5000)]),
            ("More than 5", [(">", 5000)]),
        ],
        bins_y=[
            ("0-15", [(">=", 0), ("<=", 0.15)]),
            ("15-30", [(">", 0.15), ("<=", 0.30)]),
            ("30-50", [(">", 0.30), ("<=", 0.50)]),
            ("50-75", [(">", 0.50), ("<=", 0.75)]),
            ("75-100", [(">", 0.75), ("<=", 1.00)]),
        ],
        labels_x_short=["0-0.75", "0.75-1.5", "1.5-2.5", "2.5-3.5", "3.5-5", "5+"],
        labels_y_short=["0-15", "15-30", "30-50", "50-75", "75-100"],
        class_fig_w=6.0, ratio_fig_w=6.6, summary_height_ratios=[6, 5], multiples_w_factor=4.4,
    ),
    dict(
        name="DISOCCUPATI_PENS",
        input_file="DISOCCUPATI_PENS_PYTHON.xlsx",
        col_x="%DISOCC", col_y="%PENSIONATI",
        ax_label_x="Share of unemployed people\nbracket (%)", ax_label_y="Share of retired people\nbracket (%)",
        bins_x=[
            ("0-7", [(">=", 0), ("<=", 0.07)]),
            ("7-14", [(">", 0.07), ("<=", 0.14)]),
            ("14-21", [(">", 0.14), ("<=", 0.21)]),
            ("21-28", [(">", 0.21), ("<=", 0.28)]),
            ("28-35", [(">", 0.28), ("<=", 0.35)]),
            ("35-44", [(">", 0.35), ("<=", 0.44)]),
        ],
        bins_y=[
            ("0-30", [(">=", 0), ("<=", 0.30)]),
            ("30-55", [(">", 0.30), ("<=", 0.55)]),
            ("55-70", [(">", 0.55), ("<=", 0.70)]),
            ("70-85", [(">", 0.70), ("<=", 0.85)]),
            ("85-100", [(">", 0.85), ("<=", 1.00)]),
        ],
        labels_x_short=["0-7", "7-14", "14-21", "21-28", "28-35", "35-44"],
        labels_y_short=["0-30", "30-55", "55-70", "70-85", "85-100"],
        class_fig_w=6.2, ratio_fig_w=6.8, summary_height_ratios=[6, 5], multiples_w_factor=4.6,
    ),
    dict(
        name="EDIFICIANNO_CONSERVAZIONE",
        input_file="EDIFICIANNO_CONSERVAZIONE_PYTHON.xlsx",
        col_x="%_PESATA_EDIF_VECCHI", col_y="%EDIF_MAL CONS",
        ax_label_x="Share of old buildings\nbracket(%)", ax_label_y="Share of poorly conserved\nbuildings bracket(%)",
        bins_x=[
            ("0-25", [(">=", 0.00), ("<=", 0.25)]),
            ("25-50", [(">", 0.25), ("<=", 0.50)]),
            ("50-70", [(">", 0.50), ("<=", 0.70)]),
            ("70-85", [(">", 0.70), ("<=", 0.85)]),
            ("85-100", [(">", 0.85), ("<=", 1.00)]),
        ],
        bins_y=[
            ("0-25", [(">=", 0.00), ("<=", 0.25)]),
            ("25-50", [(">", 0.25), ("<=", 0.50)]),
            ("50-70", [(">", 0.50), ("<=", 0.70)]),
            ("70-85", [(">", 0.70), ("<=", 0.85)]),
            ("85-100", [(">", 0.85), ("<=", 1.00)]),
        ],
        # nessuna versione "short" nell'originale: le etichette sono gia' brevi
        labels_x_short=None,
        labels_y_short=None,
        class_fig_w=6.0, ratio_fig_w=6.6, summary_height_ratios=[6, 4], multiples_w_factor=4.4,
    ),
    dict(
        name="REDDITO_COMPONENTI",
        input_file="REDDITO_COMPONENTI_PYTHON.xlsx",
        col_x="REDDITO", col_y="NUM COMP ARROT",
        ax_label_x="Annual income bracket\n(thousands €)", ax_label_y="Household size (n.)",
        bins_x=[
            ("0-15", [(">=", 0), ("<=", 15000)]),
            ("15-30", [(">", 15000), ("<=", 30000)]),
            ("30-50", [(">", 30000), ("<=", 50000)]),
            ("50-75", [(">", 50000), ("<=", 75000)]),
            ("75-100", [(">", 75000), ("<=", 100000)]),
            ("More than 100", [(">", 100000)]),
        ],
        bins_y=[
            ("1", [("=", 1)]),
            ("2", [("=", 2)]),
            ("3", [("=", 3)]),
            ("More than 4", [(">=", 4)]),
        ],
        labels_x_short=["0-15", "15-30", "30-50", "50-75", "75-100", "100+"],
        labels_y_short=["1", "2", "3", "4+"],
        class_fig_w=6.0, ratio_fig_w=6.6, summary_height_ratios=[6, 4], multiples_w_factor=4.4,
    ),
    dict(
        name="RISPARMI_PESOBOLL",
        input_file="RISPARMI_PESOBOLL_PYTHON.xlsx",
        col_x="RISPARMIO", col_y="P_bol",
        ax_label_x="Annual savings capacity bracket\n(thousands €)", ax_label_y="Energy bill weight on income (%)",
        bins_x=[
            ("-9-0", [(">=", -9000), ("<=", 0)]),
            ("0-2.5", [(">", 0), ("<=", 2500)]),
            ("2.5-5", [(">", 2500), ("<=", 5000)]),
            ("5-10", [(">", 5000), ("<=", 10000)]),
            ("10-30", [(">", 10000), ("<=", 30000)]),
            ("More than 30", [(">", 30000)]),
        ],
        bins_y=[
            ("2-3", [(">=", 0.02), ("<=", 0.03)]),
            ("3-4", [(">", 0.03), ("<=", 0.04)]),
            ("4-5", [(">", 0.04), ("<=", 0.05)]),
            ("5-6", [(">", 0.05), ("<=", 0.06)]),
            ("6-7", [(">", 0.06), ("<=", 0.07)]),
            ("7-8.5", [(">", 0.07), ("<=", 0.085)]),
        ],
        labels_x_short=["-9-0", "0-2.5", "2.5-5", "5-10", "10-30", "30+"],
        labels_y_short=["2-3", "3-4", "4-5", "5-6", "6-7", "7-8.5"],
        class_fig_w=6.0, ratio_fig_w=6.6, summary_height_ratios=[6, 6], multiples_w_factor=4.4,
    ),
    dict(
        name="UTENZE_PURCHPOWER",
        input_file="UTENZE_PURCHPOWER_PYTHON.xlsx",
        col_x="PURCHASING_POWER", col_y="C_UTENZE",
        ax_label_x="Purchasing power bracket\n(thousands €)", ax_label_y="Utility bill expenditure\nbracket (thousands €)",
        bins_x=[
            ("0-15", [(">=", 0), ("<=", 15000)]),
            ("15-30", [(">", 15000), ("<=", 30000)]),
            ("30-50", [(">", 30000), ("<=", 50000)]),
            ("50-75", [(">", 50000), ("<=", 75000)]),
            ("75-100", [(">", 75000), ("<=", 100000)]),
            ("More than 100", [(">", 100000)]),
        ],
        bins_y=[
            ("0-1", [(">=", 0), ("<=", 1000)]),
            ("1-1.5", [(">", 1000), ("<=", 1500)]),
            ("1.5-3", [(">", 1500), ("<=", 3000)]),
            ("3-4.5", [(">", 3000), ("<=", 4500)]),
            ("4.5-6", [(">", 4500), ("<=", 6000)]),
            ("More than 6", [(">", 6000)]),
        ],
        labels_x_short=["0-15", "15-30", "30-50", "50-75", "75-100", "100+"],
        labels_y_short=["0-1", "1-1.5", "1.5-3", "3-4.5", "4.5-6", "6+"],
        class_fig_w=6.4, ratio_fig_w=7.0, summary_height_ratios=[6, 4], multiples_w_factor=4.8,
    ),
]


# ============================================================
# FUNZIONI GENERICHE DI CALCOLO
# ============================================================
def to_numeric_fraction(series):
    """Converte in float eventuali valori testuali tipo '0,42' (virgola come
    separatore decimale) o con simbolo '%', risultato tipico di celle Excel
    costruite per concatenazione. Se i valori sono gia' numerici, non fa
    nulla (no-op sicuro per tutti i dataset, non solo per quello che in
    origine ne aveva bisogno)."""
    if series.dtype == object:
        series = (
            series.astype(str)
            .str.strip()
            .str.replace("%", "", regex=False)
            .str.replace(",", ".", regex=False)
        )
        series = pd.to_numeric(series, errors="coerce")
    return series.astype(float)


def apply_conditions(series, conditions):
    mask = pd.Series(True, index=series.index)
    for op, val in conditions:
        if op == ">=":
            mask &= series >= val
        elif op == "<":
            mask &= series < val
        elif op == "<=":
            mask &= series <= val
        elif op == "=":
            mask &= series == val
        elif op == ">":
            mask &= series > val
    return mask


def crossed_tables(df, col_x, col_y, bins_x, bins_y, target_col):
    """Ricalcola tabella1 (count), tabella2 (sum), tabella3 (count>0), tabella4 (%)."""
    n_x, n_y = len(bins_x), len(bins_y)
    t1 = np.zeros((n_x, n_y))
    t2 = np.zeros((n_x, n_y))
    t3 = np.zeros((n_x, n_y))
    for i, (_, x_cond) in enumerate(bins_x):
        x_mask = apply_conditions(df[col_x], x_cond)
        for j, (_, y_cond) in enumerate(bins_y):
            y_mask = apply_conditions(df[col_y], y_cond)
            combined = x_mask & y_mask
            t1[i, j] = combined.sum()
            t2[i, j] = df.loc[combined, target_col].sum()
            t3[i, j] = (combined & (df[target_col] > 0)).sum()
    with np.errstate(invalid="ignore", divide="ignore"):
        t4 = np.where(t1 > 0, t3 / t1 * 100, np.nan)
    return t1, t2, t3, t4


def marginal_table(df, bins, bin_col, class_cols):
    """% celle con intervento(>0) per fascia (solo asse x o solo asse y) x classi."""
    out = np.full((len(bins), len(class_cols)), np.nan)
    for i, (_, cond) in enumerate(bins):
        mask = apply_conditions(df[bin_col], cond)
        n_tot = mask.sum()
        if n_tot == 0:
            continue
        for j, cc in enumerate(class_cols):
            n_int = (mask & (df[cc] > 0)).sum()
            out[i, j] = n_int / n_tot * 100
    return out


def flip_vertical(data, labels):
    """Inverte l'ordine delle righe: la fascia piu' bassa va in fondo al grafico
    (asse verticale che sale dal basso verso l'alto), non piu' in cima come
    nella tabella. Dati ed etichette vengono invertiti insieme, quindi restano
    allineati riga per riga."""
    return data[::-1, :], list(reversed(labels))


def cmap_with_mask(name):
    cmap = copy.copy(matplotlib.colormaps[name])
    cmap.set_bad(MASK_COLOR)
    return cmap


def annotate(ax, data, fmt):
    for i in range(data.shape[0]):
        for j in range(data.shape[1]):
            v = data[i, j]
            if not np.isnan(v):
                ax.text(j, i, fmt.format(v), ha="center", va="center", fontsize=12)


def style_axes(ax, row_labels, col_labels, title):
    ax.set_xticks(range(len(col_labels)))
    # Ruotiamo le etichette dell'asse x solo se sono "lunghe" (es. fasce
    # numeriche tipo "75-100" o "More than 5"), che altrimenti si
    # sovrappongono. Le etichette corte (es. classi energetiche A4, B, C...)
    # restano orizzontali, dove sono piu' leggibili.
    max_len = max(len(str(lab)) for lab in col_labels) if len(col_labels) else 0
    if max_len > 3:
        ax.set_xticklabels(col_labels, fontsize=10, rotation=30, ha="right", rotation_mode="anchor")
    else:
        ax.set_xticklabels(col_labels, fontsize=10, ha="center")
    ax.set_yticks(range(len(row_labels)))
    ax.set_yticklabels(row_labels, fontsize=10)
    if title:
        ax.set_title(wrap_text(title, width=40), fontsize=11)


def draw_count_heatmap(ax, data, exists, row_labels, col_labels, title, cbar_label, fig):
    # NaN dove la combinazione non esiste affatto (t1==0) -> grigio (cmap.set_bad)
    plot_data = np.where(exists, data, np.nan)
    masked = np.ma.masked_where(np.isnan(plot_data) | (plot_data <= 0), plot_data)
    valid = plot_data[(~np.isnan(plot_data)) & (plot_data > 0)]
    vmax = valid.max() if len(valid) else 1
    norm = LogNorm(vmin=1, vmax=max(vmax, 1.0001))
    im = ax.imshow(masked, cmap=cmap_with_mask("RdYlGn"), norm=norm, aspect="auto")

    # celle esistenti (exists=True) ma valore zero -> sfondo bianco esplicito
    # sopra al grigio di default, per distinguerle da "non esiste"
    for i in range(data.shape[0]):
        for j in range(data.shape[1]):
            if exists[i, j] and data[i, j] <= 0:
                ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1,
                                            facecolor="white", edgecolor="none", zorder=0.5))

    style_axes(ax, row_labels, col_labels, title)
    annotate(ax, plot_data, "{:.0f}")
    if cbar_label:
        fig.colorbar(im, ax=ax, shrink=0.85, label=wrap_text(cbar_label + " (log scale)", width=28))
    return im


def draw_pct_heatmap(ax, data, row_labels, col_labels, title, cbar_label, fig,
                      vmin=0, vmax=100, fmt="{:.2f}", cmap_name="RdYlGn"):
    masked = np.ma.masked_invalid(data)
    im = ax.imshow(masked, cmap=cmap_with_mask(cmap_name), vmin=vmin, vmax=vmax, aspect="auto")
    style_axes(ax, row_labels, col_labels, title)
    annotate(ax, data, fmt)
    if cbar_label:
        fig.colorbar(im, ax=ax, shrink=0.85, label=wrap_text(cbar_label, width=28))
    return im


def ratio_to_mean(data):
    valid = data[~np.isnan(data)]
    if len(valid) == 0 or valid.mean() <= 0:
        return None, 0
    mean_val = valid.mean()
    return data / mean_val * 100, mean_val


def draw_ratio_heatmap(ax, data, row_labels, col_labels, title, fig):
    ratio, mean_val = ratio_to_mean(data)
    if ratio is None:
        ratio = np.full_like(data, np.nan)
    masked = np.ma.masked_invalid(ratio)
    vmax_ratio = np.nanmax(ratio) if np.any(~np.isnan(ratio)) else 200
    vmax_ratio = max(200.0, float(np.ceil(vmax_ratio / 50) * 50))
    norm = TwoSlopeNorm(vmin=0, vcenter=100, vmax=vmax_ratio)
    im = ax.imshow(masked, cmap=cmap_with_mask("RdYlGn"), norm=norm, aspect="auto")
    style_axes(ax, row_labels, col_labels, title)
    for i in range(data.shape[0]):
        for j in range(data.shape[1]):
            v = data[i, j]
            if not np.isnan(v):
                ax.text(j, i, f"{v:.1f}%", ha="center", va="center", fontsize=12)
    return im, norm, mean_val


def ratio_colorbar_ticks(vmax):
    ticks = [0, 50, 100, 150, 200]
    labels = ["0", "x0.5", "Avg.", "x1.5", "x2.0"]
    v = 250
    while v <= vmax:
        ticks.append(v)
        labels.append(f"x{v/100:.1f}")
        v += 50
    return ticks, labels


def mean_val_str(t4):
    _, m = ratio_to_mean(t4)
    return f"{m:.1f}%"


# ============================================================
# DISEGNO DELLE IMMAGINI (generico, parametrizzato dalla config)
# ============================================================
def make_class_heatmaps(df, cfg, group, class_token, target_col, out_dir):
    labels_x = [b[0] for b in cfg["bins_x"]]
    t1, t2, t3, t4 = crossed_tables(df, cfg["col_x"], cfg["col_y"], cfg["bins_x"], cfg["bins_y"], target_col)
    t1, row_labels = flip_vertical(t1, labels_x)
    t2, _ = flip_vertical(t2, labels_x)
    t3, _ = flip_vertical(t3, labels_x)
    t4, _ = flip_vertical(t4, labels_x)
    exists = t1 > 0
    out_dir.mkdir(parents=True, exist_ok=True)
    label = f"{GROUP_TITLE[group]} - class {class_token}" if class_token != "totale" else f"{GROUP_TITLE[group]} - all classes"
    gf, ct = GROUP_FOLDER[group], class_token
    col_labels = [b[0] for b in cfg["bins_y"]]
    ax_x, ax_y = cfg["ax_label_x"], cfg["ax_label_y"]
    cw = cfg["class_fig_w"]

    fig, ax = plt.subplots(figsize=(cw, 4.2))
    draw_count_heatmap(ax, t3, exists, row_labels, col_labels,
                        f"Census tracts with interventions - {label}", "Number of census tracts with interventions", fig)
    ax.set_xlabel(ax_y)
    ax.set_ylabel(ax_x)
    fig.tight_layout()
    fig.savefig(out_dir / f"heatmap_celle_{gf}_{ct}.png", dpi=600, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(cw, 4.2))
    draw_count_heatmap(ax, t2, exists, row_labels, col_labels,
                        f"Number of interventions - {label}", "Number of interventions", fig)
    ax.set_xlabel(ax_y)
    ax.set_ylabel(ax_x)
    fig.tight_layout()
    fig.savefig(out_dir / f"heatmap_interventi_{gf}_{ct}.png", dpi=600, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(cw, 4.2))
    draw_pct_heatmap(ax, t4, row_labels, col_labels,
                      f"% Census tracts with interventions - {label}", "% of census tracts with interventions", fig)
    ax.set_xlabel(ax_y)
    ax.set_ylabel(ax_x)
    fig.tight_layout()
    fig.savefig(out_dir / f"heatmap_percentuale_{gf}_{ct}.png", dpi=600, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(cfg["ratio_fig_w"], 4.2))
    im, norm, mv = draw_ratio_heatmap(ax, t4, row_labels, col_labels,
                                       f"% vs class average - {label} (avg={mean_val_str(t4)})", fig)
    ax.set_title(wrap_text(f"% vs class average - {label} (avg={mean_val_str(t4)})", width=45), fontsize=9)
    cbar = fig.colorbar(im, ax=ax, shrink=0.85, label=wrap_text("Proportion relative to the class average", width=28))
    ticks, labels = ratio_colorbar_ticks(norm.vmax)
    cbar.set_ticks(ticks)
    cbar.set_ticklabels(labels)
    ax.set_xlabel(ax_y)
    ax.set_ylabel(ax_x)
    fig.tight_layout()
    fig.savefig(out_dir / f"heatmap_percentuale_semaforo_{gf}_{ct}.png", dpi=600, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)


def make_summary_figures(df, cfg, out_dir):
    out_dir.mkdir(parents=True, exist_ok=True)
    labels_x = [b[0] for b in cfg["bins_x"]]
    labels_y = [b[0] for b in cfg["bins_y"]]
    ax_x, ax_y = cfg["ax_label_x"], cfg["ax_label_y"]

    for group, suffix in GROUPS.items():
        class_cols = [f"{c}_{suffix}" for c in CLASSES]
        table_a = marginal_table(df, cfg["bins_x"], cfg["col_x"], class_cols)
        table_b = marginal_table(df, cfg["bins_y"], cfg["col_y"], class_cols)
        table_a, row_labels_a = flip_vertical(table_a, labels_x)
        table_b, row_labels_b = flip_vertical(table_b, labels_y)

        valid = np.concatenate([table_a[~np.isnan(table_a)], table_b[~np.isnan(table_b)]])
        vmax = float(np.ceil(valid.max())) if len(valid) else 1
        vmax = max(vmax, 1)

        fig, axes = plt.subplots(2, 1, figsize=(9, 8), height_ratios=cfg["summary_height_ratios"])
        draw_pct_heatmap(axes[0], table_a, row_labels_a, CLASSES,
                          f"Intervention rate by {ax_x.lower()} - {GROUP_TITLE[group]}",
                          "% of tracts with interventions", fig, vmin=0, vmax=vmax, fmt="{:.1f}")
        axes[0].set_xlabel(AX_LABEL_CLASS)
        axes[0].set_ylabel(ax_x)

        draw_pct_heatmap(axes[1], table_b, row_labels_b, CLASSES,
                          f"Intervention rate by {ax_y.lower()} - {GROUP_TITLE[group]}",
                          "% of tracts with interventions", fig, vmin=0, vmax=vmax, fmt="{:.1f}")
        axes[1].set_xlabel(AX_LABEL_CLASS)
        axes[1].set_ylabel(ax_y)

        fig.suptitle(wrap_text(f"{GROUP_TITLE[group]} interventions by energy class - summary overview", width=70), fontsize=15)
        fig.tight_layout()
        fig.savefig(out_dir / f"riepilogo_{GROUP_FOLDER[group]}.png", dpi=600, bbox_inches="tight", pad_inches=0.15)
        plt.close(fig)


def make_multiples(df, cfg, out_dir):
    out_dir.mkdir(parents=True, exist_ok=True)
    n_col, n_row = 5, 2
    labels_x_short = cfg["labels_x_short"] or [b[0] for b in cfg["bins_x"]]
    labels_y_short = cfg["labels_y_short"] or [b[0] for b in cfg["bins_y"]]
    ax_x, ax_y = cfg["ax_label_x"], cfg["ax_label_y"]

    for group, suffix in GROUPS.items():
        tables, means = [], []
        for c in CLASSES:
            _, _, _, t4 = crossed_tables(df, cfg["col_x"], cfg["col_y"], cfg["bins_x"], cfg["bins_y"], f"{c}_{suffix}")
            t4, row_labels_m = flip_vertical(t4, labels_x_short)
            tables.append(t4)
            _, m = ratio_to_mean(t4)
            means.append(m)

        ratios = []
        vmax_global = 200.0
        for t, m in zip(tables, means):
            if m > 0:
                r = t / m * 100
                valid_r = r[~np.isnan(r)]
                if len(valid_r):
                    vmax_global = max(vmax_global, valid_r.max())
            else:
                r = np.full_like(t, np.nan)
            ratios.append(r)
        vmax_global = float(np.ceil(vmax_global / 50) * 50)
        norm = TwoSlopeNorm(vmin=0, vcenter=100, vmax=vmax_global)

        # constrained_layout gestisce da solo lo spazio per titoli/assi/colorbar,
        # evitando che le etichette finiscano sovrapposte ai grafici vicini
        w = cfg["multiples_w_factor"]
        fig, axes = plt.subplots(n_row, n_col, figsize=(w * n_col, 4.6 * n_row),
                                  constrained_layout=True)
        im = None
        for i, (c, t, r, m) in enumerate(zip(CLASSES, tables, ratios, means)):
            row, col = divmod(i, n_col)
            ax = axes[row, col]
            ax.set_facecolor(MASK_COLOR)
            masked = np.ma.masked_invalid(r)
            im = ax.imshow(masked, cmap=cmap_with_mask("RdYlGn"), norm=norm, aspect="auto")
            style_axes(ax, row_labels_m, labels_y_short, f"{c} — mean {m:.1f}%")
            for ii in range(t.shape[0]):
                for jj in range(t.shape[1]):
                    v = t[ii, jj]
                    if not np.isnan(v):
                        ax.text(jj, ii, f"{v:.1f}%", ha="center", va="center", fontsize=9)
            if col == 0:
                ax.set_ylabel(ax_x, fontsize=10)
            if row == n_row - 1:
                ax.set_xlabel(ax_y, fontsize=10)

        for i in range(len(CLASSES), n_row * n_col):
            row, col = divmod(i, n_col)
            axes[row, col].axis("off")

        suptitle_line1 = wrap_text(f"Share of tracts with interventions - {GROUP_TITLE[group]}", width=90)
        suptitle_line2 = wrap_text(f"by {ax_x.lower()} and {ax_y.lower()} — relative to each class's own average", width=90)
        fig.suptitle(f"{suptitle_line1}\n{suptitle_line2}", fontsize=15)
        cbar = fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.7, pad=0.02,
                             label=wrap_text("Proportion relative to the class average", width=28))
        ticks, labels = ratio_colorbar_ticks(vmax_global)
        cbar.set_ticks(ticks)
        cbar.set_ticklabels(labels)

        fig.savefig(out_dir / f"multiples_{GROUP_FOLDER[group]}.png", dpi=600, bbox_inches="tight", pad_inches=0.15)
        plt.close(fig)


# ============================================================
# SELF-TEST (unico metodo per tutti i dataset: ricalcolo
# indipendente con pd.cut + crosstab, confrontato con crossed_tables())
# ============================================================
def bin_edges(bins):
    """Deriva i confini numerici (per pd.cut, right=True) dalla lista di
    fasce (label, [(operatore, valore), ...]) usata anche per COUNTIFS/
    SUMIFS. Il primo confine e' sempre -inf (coerente con gli script
    originali); l'ultimo e' +inf se l'ultima fascia e' aperta verso l'alto
    (nessuna condizione "<=", "<" o "="), altrimenti e' il suo limite
    superiore. Gestisce anche fasce a valore esatto (operatore "=", usate
    ad es. per il numero di componenti familiari 1/2/3), trattando il
    valore come limite superiore della fascia (funziona perche' i valori
    sono interi consecutivi e right=True in pd.cut)."""
    edges = [-np.inf]
    for _, conds in bins[:-1]:
        upper = next(v for op, v in conds if op in ("<=", "<", "="))
        edges.append(upper)
    last_uppers = [v for op, v in bins[-1][1] if op in ("<=", "<", "=")]
    edges.append(last_uppers[-1] if last_uppers else np.inf)
    return edges


def independent_crosscheck(df, cfg, target_col):
    """Ricalcola tabella3 (count>0) con un metodo indipendente (pd.cut +
    crosstab) per confrontarla con quella prodotta da crossed_tables()."""
    labels_x = [b[0] for b in cfg["bins_x"]]
    labels_y = [b[0] for b in cfg["bins_y"]]
    x_bin = pd.cut(df[cfg["col_x"]], bins=bin_edges(cfg["bins_x"]), labels=labels_x, right=True)
    y_bin = pd.cut(df[cfg["col_y"]], bins=bin_edges(cfg["bins_y"]), labels=labels_y, right=True)

    mask_interv = df[target_col] > 0
    ct = pd.crosstab(x_bin[mask_interv], y_bin[mask_interv])
    ct = ct.reindex(index=labels_x, columns=labels_y, fill_value=0)
    return ct.values


def self_test(df, cfg):
    """Controlla che crossed_tables() e un ricalcolo indipendente (pd.cut +
    crosstab) diano lo stesso risultato per la tabella 3 (celle con
    intervento>0), su una colonna a scelta. Se qualcosa non torna, si ferma
    subito con un errore chiaro invece di produrre decine di immagini
    sbagliate in silenzio."""
    check_col = "A3_RISTRU"
    _, _, t3, _ = crossed_tables(df, cfg["col_x"], cfg["col_y"], cfg["bins_x"], cfg["bins_y"], check_col)
    t3_check = independent_crosscheck(df, cfg, check_col)
    if not np.array_equal(t3.astype(int), t3_check.astype(int)):
        print(f"[{cfg['name']}] ATTENZIONE - AUTOTEST FALLITO")
        print(f"crossed_tables() su colonna {check_col}:")
        print(t3.astype(int))
        print("Ricalcolo indipendente (pd.cut + crosstab):")
        print(t3_check.astype(int))
        raise SystemExit(
            f"[{cfg['name']}] I due metodi di calcolo non concordano: verifica le fasce/colonne "
            f"usate ({cfg['col_x']}, {cfg['col_y']}) nel foglio 'Dati'."
        )
    print(f"[{cfg['name']}] Autotest superato: crossed_tables() e il ricalcolo indipendente concordano.")


# ============================================================
# PIPELINE PER UN SINGOLO DATASET
# ============================================================
def process_dataset(cfg):
    input_path = INPUT_DIR / cfg["input_file"]
    out_dir = IMAGES_ROOT / cfg["name"]

    df = pd.read_excel(input_path, sheet_name="Dati")
    df[cfg["col_x"]] = to_numeric_fraction(df[cfg["col_x"]])
    df[cfg["col_y"]] = to_numeric_fraction(df[cfg["col_y"]])

    self_test(df, cfg)
    n_images = 0

    for group, suffix in GROUPS.items():
        group_dir = out_dir / GROUP_FOLDER[group]
        make_class_heatmaps(df, cfg, group, "totale", group, group_dir / "totale")
        n_images += 4
        for c in CLASSES:
            make_class_heatmaps(df, cfg, group, c, f"{c}_{suffix}", group_dir / c)
            n_images += 4

    make_summary_figures(df, cfg, out_dir / "riepilogo")
    n_images += 3
    make_multiples(df, cfg, out_dir / "multiples")
    n_images += 3

    print(f"[{cfg['name']}] generate {n_images} immagini in {out_dir}")


# ============================================================
# MAIN
# ============================================================
def main():
    for cfg in DATASETS:
        try:
            process_dataset(cfg)
        except FileNotFoundError as e:
            print(f"[{cfg['name']}] SALTATO - file non trovato: {e}")
        except KeyError as e:
            print(f"[{cfg['name']}] SALTATO - colonna non trovata nel file: {e}")


if __name__ == "__main__":
    main()
