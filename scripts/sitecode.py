import re
EL=r'(?<![A-Za-z])(Al|Fe|Zr|La|Ce|Cu|Co|Ni|Mn|Zn|Ti|Mg|Cr|Ag|Bi|Mo|Ga|Ru|Pd|Pt|Au|Ir|Rh|Sm|Gd|Nd|Eu|Tb|Ca|Sr|Hf|Nb|Ta|Sc|Y|V)(?![a-z])'
NM=(r'alumin|\balum\b|ferric|ferrous|\biron\b|zirconium|lanthan|cerium|copper|cobalt|nickel|manganese|zinc|titan|magnesium|chromium|silver|bismuth|molybden|calcium|'
    r'\bPACl?\b|polyalumin|polyferric|\bPFS\b|magnetite|hematite|goethite|ferrihydrite|birnessite|prussian|hexacyano|UiO|MIL-|ZIF|HKUST|MOF-\d|CAU-|CALF|paddlewheel|'
    r'open metal|metal node|metal ion|metal identity|metal type|metal cent|metal–|metal-|metal characteristics|metal electroneg|metal radius|metal substitution|metal oxidation|'
    r'single-atom|\bSACs?\b|\bM–N|TM–N|\bM-N|transition-metal|oxidation state|coordination environment|coordination number|local coordination|donor|SBU|\bnodes?\b|metal surface|'
    r'single atoms?|single metal atom|dual-atom|dual-site|\bTM\b|metal sites?\b|metal pairs|central metal|coordination sphere|dopant sites|M1M2|surface complexation|uranyl|chelator|metalloprotein|B-site|Zn4O|trimer|LDH M|M\(II\)|M2\+|metal composition')
def named(site,area):
    s=str(site).strip()
    if s.lower().startswith('none') or s in ('-','','nan'): return False
    if area=='Coagulation' and not re.search(r'Al13|Keggin|speciation|hydrolysis species',s): return False
    if re.search(r'not identified|not specified|unspecified',s,re.I): return False
    return bool(re.search(EL,s) or re.search(NM,s,re.I))
def coag_metal(site):
    s=str(site)
    return bool(re.search(EL,s) or re.search(r'alum|ferric|ferrous|\biron\b|\bPACl?\b|polyalumin|polyferric|\bPFS\b',s,re.I))
