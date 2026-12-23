"""Write the source data for every figure: one Excel file per figure, one sheet per chart panel.
Run after run_all.sh. Usage: python make_source_data.py OUTPUT_FOLDER
Schematic, structure and mechanism panels have no sheet; each workbook's README lists them."""
import json, sys, os, glob
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter
OUT = sys.argv[1] if len(sys.argv) > 1 else 'Source data'
os.makedirs(OUT, exist_ok=True)
S = json.load(open('stats.json'))
def J(name):
    p = f'figs/source/{name}.json' if os.path.exists(f'figs/source/{name}.json') else f'fig9/source/{name}.json'
    return {k: pd.DataFrame(v['data'], columns=v['columns']) for k, v in json.load(open(p, encoding='utf-8')).items()}
def one(name, panel):
    t = J(name)
    return [(panel if len(t) == 1 else f'{panel} {k}', df) for k, df in t.items()]
flow = pd.read_excel('data/Data_file_1_evidence_audit.xlsx', 'search_and_flow')
ex = pd.read_excel('data/Data_file_1_evidence_audit.xlsx', 'excluded', keep_default_na=False)
exs = ex.groupby(['source', 'stage', 'reason_class']).size().reset_index(name='records')
P = S['P_all']
ladder = pd.DataFrame([('Random split', P['split']['random']), ('Temporal hold-out', P['split']['temporal']),
                       ('Grouped or external test', P['split']['grouped'] + P['split']['external']),
                       ('Prospective conditions tested', P['prosp_cond']), ('New material made and measured', int(P['prosp_mat'].split('/')[0])),
                       ('Split not stated (not on the ladder)', P['split']['not stated'])], columns=['rung', 'predictive studies'])
# values reported in the cited studies (Section 5.2 and Table S4)
acc = pd.DataFrame([('Qwen3-MAX', 93.5, '49-paper benchmark'), ('Claude Opus 4.1', 92.9, '49-paper benchmark'), ('Claude Sonnet 4.5', 91.0, '49-paper benchmark'),
                    ('Gemini 3 Pro', 90.5, '49-paper benchmark'), ('DeepSeek-R1', 90.3, '49-paper benchmark'), ('GPT-4o', 86.0, '49-paper benchmark'),
                    ('MOF-ChemUnity props', 89.0, 'MOF-ChemUnity'), ('L2M3 categorisation', 95.0, 'L2M3'), ('L2M3 surface area', 99.4, 'L2M3'),
                    ('ChatMOF generation', 87.5, 'ChatMOF'), ('ChatMOF search', 96.9, 'ChatMOF')], columns=['task or model', 'reported F1 or accuracy (%)', 'study'])
rej = pd.DataFrame([('Base LLM', 0.005, 'about 0'), ('Fine-tuned LLM', 0.61, '0.61'), ('Fine-tuned LLM + knowledge', 0.80, '0.80'), ('Gradient boosting', 0.80, 'above 0.80')],
                   columns=['model', 'test R2 (bar height)', 'reported value'])
ret = pd.DataFrame([(1,'H','FA',100),(17,'H','FA',140),(21,'H','FA',140),(29,'H','FA',120),(32,'H','TFA',120),(33,'H','TFA',120),(35,'H','FA/HCl',120),(41,'H','FA/H2O',120),(46,'H','FA/H2O',120),(52,'H','FA/H2O',140),
                    (54,'oF','FA',140),(56,'oF','FA/H2O',140),(60,'oF','FA/H2O',140),(63,'oF','FA/H2O',120),(69,'oF','FA/H2O',120),(71,'mF','FA/H2O',120),(73,'mF','FA/H2O',110),(78,'mF','FA/H2O',120),(79,'mF','FA/H2O',120),
                    (82,'CH3','FA/H2O',120),(84,'CH3','FA/H2O',130),(86,'CH3','FA/H2O',130),(91,'CH3','FA/H2O',150)], columns=['experiment number', 'BTB linker substituent', 'modulator', 'temperature (C)'])
FIG = {
 'Figure 1': ([*one('F1a_right', 'a'), *one('F1b', 'b'), *one('F1c', 'c')], 'Panel a: the motif structures are drawn from CIFs (no source data); the sheet gives the study counts behind the dots and badges.'),
 'Figure 2': ([*one('F3b', 'b'), *one('F3c', 'c'), *one('F3d', 'd'), *one('F3f', 'f')], 'Panels a and e are schematics of the node chemistry and of the two attack routes (no source data); panel f is from Leus et al. (2016), Data file 2 sheet pH_window_Leus2016.'),
 'Figure 4': ([('a', ladder), *one('F4b', 'b'), *one('F4c', 'c'), *one('F4d', 'd'), *one('F4e', 'e')], ''),
 'Figure 6': ([*one('F5b', 'b'), ('c', acc), *one('F5d_lamof', 'd'), ('e', ret)], 'Panel a is a schematic of the extraction workflow (no source data). Panels b-e give values reported in the cited studies; panel d is from Table 1 and Figure 1 of Zheng et al. (2023) (data/lamof_zheng2023.csv), and its linker skeletal cores are schematics.'),
 'Figure 7': ([*one('F6b', 'b'), *one('F6c', 'c'), *one('F6d', 'd')], 'Panel a is a schematic of the agent architecture (no source data).'),
 'Figure 8': ([*one('F7b', 'b'), *one('F7c', 'c'), *one('F7d', 'd'), *one('F7e', 'e')], 'Panel a shows the MOF-801 structure, a schematic isotherm and the daily cycle (no source data).'),
 'Figure 10': ([*one('F8g', 'g'), *one('F8h', 'h')], 'Panels a-f are coordination-site schematics (no source data).'),
 'Figure 11': ([*[(k, v) for k, v in J('Fig9').items()]], 'Panel a shows hydrolysis species and a schematic speciation diagram (no source data).'),
 'Figure S1': ([('flow', flow), ('exclusions', exs), *one('FS1_bar', 'domain bar')], ''),
 'Figure S2': ([*one('F2b', 'a'), *one('F2c', 'b'), *one('F2d', 'c'), *one('F2e', 'd')], ''),
 'Figure S3': ([*one('FS2', 'a-c'), *one('FS2d', 'd'), *one('FS2e', 'e')], 'Panels a-c are coagulation, sorption and catalysis; column area group. Panels d and e are the input types and reported R2 of the 502 predictive models.'),
 'Figure S4': ([*one('FS3', 'data')], ''),
 'Figure S5': ([*one('FS4', 'a-b')], 'Panel a is the histogram of measured/bound; panel b plots it against alpha for alpha <= 0.75.'),
 'Figure S7': ([*one('FS5', 'data')], ''),
}
HB = Font(bold=True)
for fig, (sheets, note) in FIG.items():
    wb = Workbook(); r = wb.active; r.title = 'README'
    r.append([f'Source data for {fig}']); r['A1'].font = HB
    r.append(['Each sheet holds the values drawn in one panel; sheet names start with the panel letter.'])
    r.append(['Record identifiers (corpus_id) refer to Data file 1; sorbents refer to Data file 2, sheet S7_sorbents.'])
    if note: r.append([note])
    r.append([]); r.append(['Sheet', 'Rows', 'Columns']); r.cell(r.max_row, 1).font = HB; r.cell(r.max_row, 2).font = HB; r.cell(r.max_row, 3).font = HB
    for sh, df in sheets:
        name = sh.replace('/', '-')[:31]
        ws = wb.create_sheet(name); ws.append(list(df.columns))
        for c in ws[1]: c.font = HB
        for row in df.itertuples(index=False): ws.append([None if (isinstance(v, float) and pd.isna(v)) else v for v in row])
        for j, col in enumerate(df.columns, 1):
            w = max([len(str(col))] + [len(str(v)) for v in df[col].head(200)]); ws.column_dimensions[get_column_letter(j)].width = min(max(10, w + 2), 70)
        ws.freeze_panes = 'A2'
        r.append([name, len(df), ', '.join(map(str, df.columns))])
    r.column_dimensions['A'].width = 22; r.column_dimensions['B'].width = 8; r.column_dimensions['C'].width = 110
    wb.save(f'{OUT}/{fig}.xlsx'); print(fig, [s for s, _ in sheets])
