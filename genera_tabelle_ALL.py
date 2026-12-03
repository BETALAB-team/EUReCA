"""
genera_tabelle_ALL.py

Script unico che sostituisce i 6 script precedenti:
  - Genera_tabelle_COSTOAFF_AFFITTI.py
  - Genera_tabelle_DISOCCUPATI_PENS.py
  - Genera_tabelle_EDIFICIANNO_CONSERVAZIONE.py
  - Genera_tabelle_REDDITO_COMPONENTI.py
  - Genera_tabelle_RISPARMI_PESOBOLL.py
  - Genera_tabelle_UTENZE_PURCHPOWER.py

La logica di generazione (formule vere COUNTIFS/SUMIFS su un foglio "Dati",
tabelle 1/2/3/4 con TOTALE riga/colonna e CHECK, foglio Riepilogo con
tabelle A/B per RIQUA/RISTRU/TOTALI) e' identica agli script originali.
Cio' che cambiava tra i 6 script (file di input/output, nomi colonne,
fasce) e' ora raccolto nella lista DATASETS qui sotto: per aggiungere,
modificare o rimuovere un'analisi basta toccare quella lista, non il
codice della pipeline.

STRUTTURA CARTELLE (nuova, come richiesto):
  INPUT_DIR  = cartella con tutti gli "Analisi_socio_eco_....xlsx" di origine
  OUTPUT_DIR = INPUT_DIR / "EXCEL_postPYTHON"  -> qui vengono salvati i
               file "<NOME>_PYTHON.xlsx" di output

NOTA: nei file di origine il foglio con i dati grezzi si chiama
"census_tracts" (non "Foglio1" come negli script precedenti).

NOTA SUL BUG DEL LOCALE ITALIANO (unificazione dei criteri COUNTIFS/SUMIFS):
  Negli script originali, 4 su 6 (COSTOAFF_AFFITTI, DISOCCUPATI_PENS,
  EDIFICIANNO_CONSERVAZIONE, RISPARMI_PESOBOLL) scrivevano il criterio come
  concatenazione testo+numero, es. ">"&0.15, cosi' Excel formatta il numero
  secondo il locale del sistema invece di leggere una stringa "congelata"
  col punto come separatore decimale (bug che con locale italiano, virgola
  al posto del punto, faceva risultare COUNTIFS/SUMIFS sempre a zero sulle
  soglie decimali). Gli altri 2 (REDDITO_COMPONENTI, UTENZE_PURCHPOWER)
  usavano ancora la vecchia forma a stringa fissa, es. ">15000" (innocua li'
  perche' le soglie sono numeri interi, ma comunque a rischio in generale).
  In questo script unificato uso SEMPRE la forma sicura con "&" per tutti
  e 6 i dataset.

Dopo la generazione apri ogni file in Excel/LibreOffice una volta (o forza
il ricalcolo con Ctrl+Alt+F9) per calcolare i valori delle formule.
"""

from pathlib import Path
import pandas as pd
from openpyxl import Workbook
from openpyxl.utils import get_column_letter

# ============================================================
# CARTELLE
# ============================================================
INPUT_DIR = Path(r"C:\Users\enric\Documents\Università\Magistrale\THESIS\Analisi economica\ANALISI SOCIOECO_RESID_only\EXCEL_origine")
OUTPUT_DIR = INPUT_DIR / "EXCEL_postPYTHON"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

CLASSES = ["A4", "A3", "A2", "A1", "B", "C", "D", "E", "F", "G"]
GROUPS = {"RIQUA": "RIQUA", "RISTRU": "RISTRU", "TOTALI": "TOTALI"}


def target_columns():
    cols = []
    for g, suffix in GROUPS.items():
        cols.append(g)
        cols.extend(f"{c}_{suffix}" for c in CLASSES)
    return cols


# ============================================================
# CONFIGURAZIONE DEI 6 DATASET
# (input_file e output_file sono solo nomi file: vengono uniti a
#  INPUT_DIR / OUTPUT_DIR nella pipeline)
# ============================================================
DATASETS = [
    dict(
        name="COSTOAFF_AFFITTI",
        input_file="Analisi_socio_eco_COSTOAFF_AFFITTI_PROPR.xlsx",
        output_file="COSTOAFF_AFFITTI_PYTHON.xlsx",
        col_x="C_AFFITTO", col_y="%FAM AFFITTO",
        label_x="COSTO AFFITTO", label_y="% FAM AFFITTO",
        bins_x=[
            ("0-0.75k", [(">=", 0), ("<=", 750)]),
            ("0.75k-1.5k", [(">", 750), ("<=", 1500)]),
            ("1.5k-2.5k", [(">", 1500), ("<=", 2500)]),
            ("2.5k-3.5k", [(">", 2500), ("<=", 3500)]),
            ("3.5k-5k", [(">", 3500), ("<=", 5000)]),
            ("More than 5k", [(">", 5000)]),
        ],
        bins_y=[
            ("0-15%", [(">=", 0), ("<=", 0.15)]),
            ("15%-30%", [(">", 0.15), ("<=", 0.30)]),
            ("30%-50%", [(">", 0.30), ("<=", 0.50)]),
            ("50%-75%", [(">", 0.50), ("<=", 0.75)]),
            ("75%-100%", [(">", 0.75), ("<=", 1.00)]),
        ],
    ),
    dict(
        name="DISOCCUPATI_PENS",
        input_file="Analisi_socio_eco_DISOCCUPATI_PENS.xlsx",
        output_file="DISOCCUPATI_PENS_PYTHON.xlsx",
        col_x="%DISOCC", col_y="%PENSIONATI",
        label_x="DISOCC", label_y="PENSIONATI",
        bins_x=[
            ("0%-7%", [(">=", 0), ("<=", 0.07)]),
            ("7%-14%", [(">", 0.07), ("<=", 0.14)]),
            ("14%-21%", [(">", 0.14), ("<=", 0.21)]),
            ("21%-28%", [(">", 0.21), ("<=", 0.28)]),
            ("28%-35%", [(">", 0.28), ("<=", 0.35)]),
            ("35%-44%", [(">", 0.35), ("<=", 0.44)]),
        ],
        bins_y=[
            ("0%-30%", [(">=", 0), ("<=", 0.30)]),
            ("30%-55%", [(">", 0.30), ("<=", 0.55)]),
            ("55%-70%", [(">", 0.55), ("<=", 0.70)]),
            ("70%-85%", [(">", 0.70), ("<=", 0.85)]),
            ("85%-100%", [(">", 0.85), ("<=", 1.00)]),
        ],
    ),
    dict(
        name="EDIFICIANNO_CONSERVAZIONE",
        input_file="Analisi_socio_eco_EDIFICIANNO_EDIFICI_CONSERVAZIONE.xlsx",
        output_file="EDIFICIANNO_CONSERVAZIONE_PYTHON.xlsx",
        col_x="%_PESATA_EDIF_VECCHI", col_y="%EDIF_MAL CONS",
        label_x="%EDIF VECCHI", label_y="%EDIF MAL CONS",
        bins_x=[
            ("0%-25%", [(">=", 0), ("<=", 0.25)]),
            ("25%-50%", [(">", 0.25), ("<=", 0.5)]),
            ("50%-70%", [(">", 0.5), ("<=", 0.7)]),
            ("70%-85%", [(">", 0.7), ("<=", 0.85)]),
            ("85%-100%", [(">", 0.85), ("<=", 1)]),
        ],
        bins_y=[
            ("0%-25%", [(">=", 0), ("<=", 0.25)]),
            ("25%-50%", [(">", 0.25), ("<=", 0.5)]),
            ("50%-70%", [(">", 0.5), ("<=", 0.7)]),
            ("70%-85%", [(">", 0.7), ("<=", 0.85)]),
            ("85%-100%", [(">", 0.85), ("<=", 1)]),
        ],
    ),
    dict(
        name="REDDITO_COMPONENTI",
        input_file="Analisi_socio_eco_REDDITO_COMPONENTI.xlsx",
        output_file="REDDITO_COMPONENTI_PYTHON.xlsx",
        col_x="REDDITO", col_y="NUM COMP ARROT",
        label_x="REDDITO", label_y="COMPONENTI",
        bins_x=[
            ("0-15k", [(">=", 0), ("<=", 15000)]),
            ("15-30k", [(">", 15000), ("<=", 30000)]),
            ("30-50k", [(">", 30000), ("<=", 50000)]),
            ("50-75k", [(">", 50000), ("<=", 75000)]),
            ("75-100k", [(">", 75000), ("<=", 100000)]),
            ("More than 100K", [(">", 100000)]),
        ],
        bins_y=[
            ("1", [("=", 1)]),
            ("2", [("=", 2)]),
            ("3", [("=", 3)]),
            ("More than 4", [(">=", 4)]),
        ],
    ),
    dict(
        name="RISPARMI_PESOBOLL",
        input_file="Analisi_socio_eco_RISPARMI_PESOBOLL.xlsx",
        output_file="RISPARMI_PESOBOLL_PYTHON.xlsx",
        col_x="RISPARMIO", col_y="P_bol",
        label_x="RISPARMIO", label_y="P_BOL",
        bins_x=[
            ("-9k-0k", [(">=", -9000), ("<=", 0)]),
            ("0k-2.5k", [(">", 0), ("<=", 2500)]),
            ("2.5k-5k", [(">", 2500), ("<=", 5000)]),
            ("5k-10k", [(">", 5000), ("<=", 10000)]),
            ("10k-30k", [(">", 10000), ("<=", 30000)]),
            ("More than 30k", [(">", 30000)]),
        ],
        bins_y=[
            ("2-3%", [(">=", 0.02), ("<=", 0.03)]),
            ("3-4%", [(">", 0.03), ("<=", 0.04)]),
            ("4-5%", [(">", 0.04), ("<=", 0.05)]),
            ("5-6%", [(">", 0.05), ("<=", 0.06)]),
            ("6-7%", [(">", 0.06), ("<=", 0.07)]),
            ("7-8.5%", [(">", 0.07), ("<=", 0.085)]),
        ],
    ),
    dict(
        name="UTENZE_PURCHPOWER",
        input_file="Analisi_socio_eco_UTENZE_PURCHPOWER.xlsx",
        output_file="UTENZE_PURCHPOWER_PYTHON.xlsx",
        col_x="PURCHASING_POWER", col_y="C_UTENZE",
        label_x="PURCHASING POWER", label_y="UTENZE",
        bins_x=[
            ("0-15k", [(">=", 0), ("<=", 15000)]),
            ("15-30k", [(">", 15000), ("<=", 30000)]),
            ("30-50k", [(">", 30000), ("<=", 50000)]),
            ("50-75k", [(">", 50000), ("<=", 75000)]),
            ("75-100k", [(">", 75000), ("<=", 100000)]),
            ("More than 100K", [(">", 100000)]),
        ],
        bins_y=[
            ("0-1k", [(">=", 0), ("<=", 1000)]),
            ("1-1.5k", [(">", 1000), ("<=", 1500)]),
            ("1.5-3k", [(">", 1500), ("<=", 3000)]),
            ("3-4.5k", [(">", 3000), ("<=", 4500)]),
            ("4.5-6k", [(">", 4500), ("<=", 6000)]),
            ("More than 6k", [(">", 6000)]),
        ],
    ),
]


# ============================================================
# FUNZIONI GENERICHE (uguali per tutti i dataset)
# ============================================================
def crit(op, val):
    """Criterio COUNTIFS/SUMIFS. Per "=" un numero puro basta (nessuna
    ambiguita' di formato). Per gli altri operatori si concatena
    l'operatore (testo) col valore numerico tramite "&", cosi' Excel
    formatta il numero secondo il locale di sistema invece di leggere una
    stringa gia' "congelata" col punto come separatore decimale (evita il
    bug del locale italiano su soglie con decimali)."""
    return str(val) if op == "=" else f'"{op}"&{val}'


def range_ref(col_letter, n_rows):
    return f"Dati!${col_letter}$2:${col_letter}${n_rows + 1}"


def countifs(conditions):
    parts = []
    for rng, op, val in conditions:
        parts.append(rng)
        parts.append(crit(op, val))
    return f"=COUNTIFS({','.join(parts)})"


def sumifs(sum_range, conditions):
    parts = [sum_range]
    for rng, op, val in conditions:
        parts.append(rng)
        parts.append(crit(op, val))
    return f"=SUMIFS({','.join(parts)})"


def build_conditions(x_col, y_col, n_rows, x_bin, y_bin):
    conds = []
    for op, val in x_bin:
        conds.append((range_ref(x_col, n_rows), op, val))
    for op, val in y_bin:
        conds.append((range_ref(y_col, n_rows), op, val))
    return conds


def write_header(ws, row, label, bins_y):
    ws.cell(row=row, column=1, value=label)
    for j, (y_label, _) in enumerate(bins_y):
        ws.cell(row=row, column=2 + j, value=y_label)
    ws.cell(row=row, column=2 + len(bins_y), value="TOTALE")


def write_count_or_sum_block(ws, start_row, title, x_col, y_col, n_rows,
                              bins_x, bins_y, header_label,
                              sum_col=None, positive_only=False):
    """Scrive un blocco (tabella 1, 2 o 3) con formule, totali riga/colonna e check."""
    ws.cell(row=start_row, column=1, value=title)
    header_row = start_row + 1
    write_header(ws, header_row, header_label, bins_y)

    first_data_row = header_row + 1
    n_y = len(bins_y)
    total_col_idx = 2 + n_y

    for i, (x_label, x_bin) in enumerate(bins_x):
        r = first_data_row + i
        ws.cell(row=r, column=1, value=x_label)
        for j, (y_label, y_bin) in enumerate(bins_y):
            conds = build_conditions(x_col, y_col, n_rows, x_bin, y_bin)
            if positive_only:
                conds = conds + [(range_ref(sum_col, n_rows), ">", 0)]
            if sum_col and not positive_only:
                formula = sumifs(range_ref(sum_col, n_rows), conds)
            else:
                formula = countifs(conds)
            ws.cell(row=r, column=2 + j, value=formula)
        first_col_letter = get_column_letter(2)
        last_col_letter = get_column_letter(1 + n_y)
        ws.cell(row=r, column=total_col_idx,
                value=f"=SUM({first_col_letter}{r}:{last_col_letter}{r})")

    total_row = first_data_row + len(bins_x)
    ws.cell(row=total_row, column=1, value="TOTALE")
    for j in range(n_y):
        col_letter = get_column_letter(2 + j)
        ws.cell(row=total_row, column=2 + j,
                value=f"=SUM({col_letter}{first_data_row}:{col_letter}{total_row - 1})")
    total_col_letter = get_column_letter(total_col_idx)
    ws.cell(row=total_row, column=total_col_idx,
            value=f"=SUM({total_col_letter}{first_data_row}:{total_col_letter}{total_row - 1})")

    check_row = total_row + 2
    ws.cell(row=check_row - 1, column=1, value="rif. somma totali riga:")
    ws.cell(row=check_row - 1, column=2, value="somma totali colonna:")
    ws.cell(row=check_row - 1, column=3, value=f"={total_col_letter}{total_row}")
    ws.cell(row=check_row, column=1, value="CHECK totale generale")
    ws.cell(row=check_row, column=2,
            value=f"=SUM(B{total_row}:{get_column_letter(1 + n_y)}{total_row})")
    ws.cell(row=check_row, column=3,
            value=f'=IF(ROUND({total_col_letter}{total_row},6)=ROUND(B{check_row},6),"OK","ERRORE")')

    return total_row, check_row, first_data_row, total_col_idx


def write_pct_block(ws, start_row, title, bins_x, bins_y, header_label,
                     t1_first_row, t1_total_row, t3_first_row, t3_total_row):
    """Tabella 4: percentuale = tabella3 / tabella1, cella per cella (anche i totali)."""
    ws.cell(row=start_row, column=1, value=title)
    header_row = start_row + 1
    write_header(ws, header_row, header_label, bins_y)
    first_data_row = header_row + 1
    n_y = len(bins_y)

    for i in range(len(bins_x) + 1):  # + riga TOTALE
        r = first_data_row + i
        t1_r = t1_first_row + i
        t3_r = t3_first_row + i
        label = bins_x[i][0] if i < len(bins_x) else "TOTALE"
        ws.cell(row=r, column=1, value=label)
        for j in range(n_y + 1):  # + colonna TOTALE
            col = 2 + j
            col_letter = get_column_letter(col)
            t1_ref = f"{col_letter}{t1_r}"
            t3_ref = f"{col_letter}{t3_r}"
            ws.cell(row=r, column=col,
                    value=f'=IFERROR({t3_ref}/{t1_ref}*100,"")')
    return first_data_row + len(bins_x)


def write_riepilogo_tabella(ws_rie, r, title, axis_label, bins, axis_col,
                             class_letters, n_rows):
    header_row = r + 1
    ws_rie.cell(row=r, column=1, value=title)
    ws_rie.cell(row=header_row, column=1, value=axis_label)
    for j, c in enumerate(CLASSES):
        ws_rie.cell(row=header_row, column=2 + j, value=c)
    for i, (label, bin_) in enumerate(bins):
        rr = header_row + 1 + i
        ws_rie.cell(row=rr, column=1, value=label)
        base_conds = [(range_ref(axis_col, n_rows), op, val) for op, val in bin_]
        denom = countifs(base_conds).lstrip("=")
        for j, cl in enumerate(class_letters):
            conds = base_conds + [(range_ref(cl, n_rows), ">", 0)]
            cnt = countifs(conds).lstrip("=")
            ws_rie.cell(row=rr, column=2 + j, value=f'=IFERROR({cnt}/({denom})*100,"")')
    return header_row + 1 + len(bins)


# ============================================================
# PIPELINE PER UN SINGOLO DATASET
# ============================================================
def process_dataset(cfg):
    input_path = INPUT_DIR / cfg["input_file"]
    output_path = OUTPUT_DIR / cfg["output_file"]

    df = pd.read_excel(input_path, sheet_name="census_tracts")
    n_rows = len(df)
    cols = target_columns()
    bins_x, bins_y = cfg["bins_x"], cfg["bins_y"]
    header_label = f'{cfg["label_x"]} \\ {cfg["label_y"]}'

    wb = Workbook()
    ws_dati = wb.active
    ws_dati.title = "Dati"
    for j, col_name in enumerate(df.columns, start=1):
        ws_dati.cell(row=1, column=j, value=col_name)
    for i, row in enumerate(df.itertuples(index=False), start=2):
        for j, val in enumerate(row, start=1):
            ws_dati.cell(row=i, column=j, value=val)

    col_letter = {name: get_column_letter(j) for j, name in enumerate(df.columns, start=1)}
    x_col = col_letter[cfg["col_x"]]
    y_col = col_letter[cfg["col_y"]]

    for col in cols:
        ws = wb.create_sheet(col[:31])
        target_col_letter = col_letter[col]

        r = 1
        t1_total_row, _, t1_first, total_col_idx = write_count_or_sum_block(
            ws, r, f"1. CONTEGGIO CELLE (COUNTIFS) - rif. colonna {col}",
            x_col, y_col, n_rows, bins_x, bins_y, header_label)
        r = t1_total_row + 4

        t2_total_row, _, t2_first, _ = write_count_or_sum_block(
            ws, r, f"2. SOMMA INTERVENTI (SUMIFS) - {col}",
            x_col, y_col, n_rows, bins_x, bins_y, header_label,
            sum_col=target_col_letter)
        r = t2_total_row + 4

        t3_total_row, _, t3_first, _ = write_count_or_sum_block(
            ws, r, f"3. CELLE CON INTERVENTI >0 (COUNTIFS) - {col}",
            x_col, y_col, n_rows, bins_x, bins_y, header_label,
            sum_col=target_col_letter, positive_only=True)
        r = t3_total_row + 4

        write_pct_block(
            ws, r, f"4. % CELLE CON INTERVENTI (tab.3 / tab.1) - {col}",
            bins_x, bins_y, header_label,
            t1_first, t1_total_row, t3_first, t3_total_row)

    # --- Foglio Riepilogo ---
    ws_rie = wb.create_sheet("Riepilogo")
    r = 1
    for g, suffix in GROUPS.items():
        class_letters = [col_letter[f"{c}_{suffix}"] for c in CLASSES]

        r_next = write_riepilogo_tabella(
            ws_rie, r,
            f"{g} - Tabella A - % celle con intervento (>0) su tot. celle della fascia {cfg['label_x']}",
            cfg["label_x"], bins_x, x_col, class_letters, n_rows)
        r = r_next + 2

        r_next = write_riepilogo_tabella(
            ws_rie, r,
            f"{g} - Tabella B - % celle con intervento (>0) su tot. celle della fascia {cfg['label_y']}",
            cfg["label_y"], bins_y, y_col, class_letters, n_rows)
        r = r_next + 3

    wb.save(output_path)
    print(f"[{cfg['name']}] creato {output_path.name} con {len(cols)} fogli di dettaglio + Riepilogo, formule vive.")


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
