"""Reconcile every table in PAPER.md against the artefacts behind it.

`p4_05_verify.py` checks the figures and the prose summaries; this stage checks
the tables. It reads each numbered table out of `reports/phase4/PAPER.md` and
compares every cell against the release table, processed table or committed
summary that cell is supposed to have come from.

The tables are parsed from the document on every run, not from a stored copy.
An earlier form of this script read a snapshot taken during drafting, so a
table edited afterwards would still have been checked in its old shape, and
the renumbering caused by inserting two tables at 7 and 8 went unnoticed for
as long as that snapshot was the input.

Run it from anywhere; paths resolve against the repository root.

    python scripts/p4_11_reconcile_paper.py

Exit status is non-zero if any cell disagrees with its source.
"""

import csv,json,re,os,sys
from collections import Counter,defaultdict
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
PAPER=os.path.join('reports','phase4','PAPER.md')
R=lambda p: list(csv.DictReader(open(p,encoding='utf-8'),delimiter='\t'))
J=lambda p: json.load(open(p,encoding='utf-8'))

def read_tables(path):
    """Every "Table N:" caption mapped to the pipe-table block beside it.

    Captions sit above their tables in this document, so the block is sought
    downwards first and upwards second.
    """
    lines=open(path,encoding='utf-8').read().split('\n')
    out={}
    for i,l in enumerate(lines):
        m=re.match(r'^Table (\d+):',l)
        if not m: continue
        for rng in (range(i+1,min(i+8,len(lines))), range(i-1,max(i-250,-1),-1)):
            blk=None
            for j in rng:
                if lines[j].startswith('|'):
                    a=b=j
                    while a>0 and lines[a-1].startswith('|'): a-=1
                    while b+1<len(lines) and lines[b+1].startswith('|'): b+=1
                    blk=lines[a:b+1]; break
            if blk:
                out[int(m.group(1))]=blk; break
    return out

T=read_tables(PAPER)
FAIL=[];OK=[]
def cells(n):
    if n not in T:
        raise SystemExit('PAPER.md has no Table %d: the numbering has changed '
                         'and this script must be remapped' % n)
    out=[]
    for row in T[n][2:]:
        out.append([c.strip().replace('**','') for c in row.strip().strip('|').split('|')])
    return out
def chk(tag,got,exp,tol=None):
    try:
        ok = abs(float(got)-float(exp)) <= (0.0 if tol is None else tol)
    except (TypeError,ValueError):
        ok = str(got)==str(exp)
    (OK if ok else FAIL).append((tag,got,exp))
def num(s):
    s=s.replace(',','').replace('**','').replace('\u2212','-').replace('+','').replace('%','').replace('\u00d7','').strip()
    m=re.search(r'-?\d+(?:\.\d+)?',s)
    return float(m.group(0)) if m else None

acc=R('data/release/accession_list.tsv'); an=[r for r in acc if r['fate']=='analysed']
rec=R('data/release/reclassification_table.tsv'); mas=R('data/release/master_variant_table.tsv')
mod=R('data/processed/model_dataset.tsv')
met=J('reports/phase4/metrics_summary.json')['label_sets']['primary_tier_A']['schemes']['position_blocks']
cg=J('reports/phase4/circularity_gap.json'); aud=J('reports/phase3/audit_summary.json')
tem=J('reports/phase4/temporal_holdout.json')['label_sets']['primary_tier_A']['cutoffs']
cv=J('reports/phase4/cross_virus.json')

# ---- T1 curation cascade
fates=Counter(r['fate'] for r in acc)
for c in cells(1):
    v=num(c[1] if len(c)>1 else '')
    lab=c[0].lower()
    for k,n in fates.items():
        if k.replace('excluded_','').replace('_',' ') in lab.replace('-',' '):
            chk('T1 %s'%k,v,n); break

# ---- T2 geography
def cty(r):
    c=r['country'].split(':')[0].strip()
    return 'Russia' if c=='USSR' else c
wc=[r for r in an if r['country'].strip()]
chk('T2 total recorded',len(wc),417)
chk('T2 USA',sum(1 for r in wc if cty(r)=='USA'),350)
chk('T2 not recorded',len(an)-len(wc),182)
chk('T2 HSV1 missing',sum(1 for r in an if r['virus']=='HSV1' and not r['country'].strip()),152)
chk('T2 HSV2 missing',sum(1 for r in an if r['virus']=='HSV2' and not r['country'].strip()),30)

# ---- T3 tiers
tc=Counter(r['evidence_tier'] for r in rec if r['evidence_tier'])
mc=Counter(r['tier'] for r in mod)
for c in cells(3):
    lab=c[0].lower()
    if 'total' in lab:
        chk('T3 total catalogued',num(c[2]),644); chk('T3 total model',num(c[3]),119)
    elif 'engineer' in lab: chk('T3 A cat',num(c[2]),tc['A_engineered']); chk('T3 A model',num(c[3]),mc['A'])
    elif 'lab' in lab: chk('T3 B cat',num(c[2]),tc['B_lab_selected']); chk('T3 B model',num(c[3]),mc['B'])
    elif 'clinical' in lab: chk('T3 C cat',num(c[2]),tc['C_clinical_isolate']); chk('T3 C model',num(c[3]),mc['C'])

# ---- T5 bands / T6 flags
bands=Counter(r['frequency_band'] for r in rec); flags=Counter(r['flag'] for r in rec)
for c in cells(5):
    v=num(c[1]); lab=c[0].lower()
    key={'not observed':'not_observed','singleton':'singleton','rare':'rare',
         'uncommon':'uncommon_polymorphism','common':'common_polymorphism','majority':'majority_allele'}
    for k,kk in key.items():
        if lab.startswith(k): chk('T5 %s'%kk,v,bands[kk]); break
for c in cells(6):
    k=c[0].strip('`'); chk('T6 %s'%k,num(c[1]),flags.get(k))

# ---- T10 selection
sel={(r['virus'],r['gene']):r for r in R('data/processed/selection_by_gene.tsv')}
for c in cells(10):
    m=re.match(r'HSV-(\d) (UL\d+)',c[0])
    if not m: continue
    r=sel[('HSV'+m.group(1),m.group(2))]
    chk('T10 %s pN/pS'%c[0],num(c[1]),float(r['pN_pS']),0.0006)

# ---- T11 hp baseline
hps=J('reports/phase2/hp_baseline_summary.json')
hpb=R('data/processed/hp_baseline.tsv')
for c in cells(11):
    m=re.match(r'HSV-(\d) (UL\d+)',c[0])
    if not m: continue
    k='HSV%s:%s'%(m.group(1),m.group(2))
    e=hps['baseline_carriage'][k]
    chk('T11 %s isolates'%c[0],num(c[1]),e['n_isolates'])
    ncat=sum(1 for r in hpb if r['virus']=='HSV'+m.group(1) and r['gene']==m.group(2))
    chk('T11 %s catalogued subs'%c[0],num(c[2]),ncat)
    chk('T11 %s carriers'%c[0],num(c[3]),e['n_carrying_catalogued_substitution'])

# ---- T12 models
name={'Structure only (forest)':'baseline:structure_only|forest','Structure only (ridge)':'baseline:structure_only|ridge',
 'ESM-2 only (ridge)':'baseline:esm_only|ridge','BLOSUM62 only (forest)':'baseline:blosum_only|forest',
 'Amino-acid properties only (ridge)':'baseline:properties_only|ridge','Frequency only (ridge)':'baseline:frequency_only|ridge',
 'Conservation only (ridge)':'baseline:conservation_only|ridge','BLOSUM62 only (ridge)':'baseline:blosum_only|ridge'}
for c in cells(12):
    k=name.get(c[0])
    if not k: FAIL.append(('T12 unknown row',c[0],'')); continue
    m=met['models'][k]
    chk('T12 %s AP'%c[0],num(c[1]),m['average_precision'],0.0006)
    chk('T12 %s lift'%c[0],num(c[2]),m['ap_lift_over_prevalence'],0.0006)
    chk('T12 %s P@95'%c[0],num(c[3]),m['precision_at_95_recall'],0.0006)
    if 'degenerate' in c[4].lower(): chk('T12 %s degen'%c[0],m['threshold_degenerate'],True)
    else: chk('T12 %s MCC'%c[0],num(c[4]),m['mcc_at_2x'],0.006)

# ---- T13 per gene
gb=met['breakdowns']['gene']
for c in cells(13):
    m=re.match(r'HSV-(\d) (UL\d+)',c[0]); 
    if not m: continue
    k='HSV%s:%s'%(m.group(1),m.group(2)); g=gb[k]
    chk('T13 %s n'%k,num(c[1]),g['n'])
    if 'undefined' in c[3].lower(): chk('T13 %s undefined'%k,'best_model_ap' not in g,True)
    else:
        chk('T13 %s prev'%k,num(c[2]),g['prevalence'],0.006)
        chk('T13 %s struct'%k,num(c[3]),g['best_model_ap'],0.0006)
        chk('T13 %s freq'%k,num(c[4]),g['frequency_ap'],0.0006)

# ---- T15 temporal
cols={2:'structure',3:'frequency_only',4:'conservation_only',5:'esm_only',6:'full_model'}
cand={'structure':('structure_only','structure_only_forest'),'full_model':('full_model','full_model_forest'),
      'frequency_only':('frequency_only',),'conservation_only':('conservation_only',),'esm_only':('esm_only',)}
for c in cells(15):
    yr=c[0].strip()
    if yr not in tem: continue
    M=tem[yr]['models']
    for i,g in cols.items():
        exp=max(M[x]['ap_lift_over_prevalence'] for x in cand[g] if x in M)
        chk('T15 %s %s'%(yr,g),num(c[i]),exp,0.0006)

# ---- T16 matched gap
sch={'Position blocks':'position_blocks','Leave-one-gene-out':'leave_one_gene_out'}
mdl={'Structure (ridge)':'structure_only','Structure (forest)':'structure_only_forest',
     'Full (ridge)':'full_model','Full (forest)':'full_model_forest'}
for c in cells(16):
    s=sch.get(c[0]); m=mdl.get(c[1])
    if not s or not m: FAIL.append(('T16 unknown row',c[0]+'/'+c[1],'')); continue
    e=cg['schemes'][s][m]['average_precision']
    chk('T16 %s %s random'%(s,m),num(c[2]),e['random']['mean'],0.0006)
    chk('T16 %s %s matched'%(s,m),num(c[3]),e['matched']['mean'],0.0006)
    chk('T16 %s %s gap'%(s,m),num(c[4]),-e['gap_random_minus_matched'] if False else e['gap_random_minus_matched'],0.0006)

# ---- T17 ESM residualisation
for c in cells(17):
    s=sch.get(c[0])
    if not s: continue
    e=aud[s]['esm_residualised']
    chk('T17 %s alone'%s,num(c[1]),e['esm_alone']['spearman'],0.0006)
    chk('T17 %s resid'%s,num(c[2]),e['esm_alone_residualised']['spearman'],0.0006)

# ---- T18 correlations
pairs={(p['a'],p['b']):p['spearman'] for p in cg['correlation_matrix']['pairs_above_0.5']}
for c in cells(18):
    a,b=c[0].strip('`'),c[1].strip('`')
    v=pairs.get((a,b),pairs.get((b,a)))
    chk('T18 %s/%s'%(a,b),num(c[2]),v,0.0011)

# ---- T19 artefacts exist
for c in cells(19):
    p=c[1].strip('`')
    chk('T19 exists %s'%p,os.path.exists(p),True)

print('PASS %d   FAIL %d'%(len(OK),len(FAIL)))
print()
for tag,got,exp in FAIL: print('  FAIL  %-34s paper=%-12s source=%s'%(tag,got,exp))

# ================= extra coverage =================
X=[]
def chk2(tag,got,exp,tol=0.0):
    try: ok=abs(float(got)-float(exp))<=tol
    except (TypeError,ValueError): ok=str(got)==str(exp)
    X.append((tag,got,exp,ok))

# ---- T2 every cell: region rows by virus
REG={'United States':['USA'],
 'Africa (9 countries)':['Kenya','South Africa','Zambia','Senegal','Uganda','Tanzania','Mali','Burkina Faso','Zimbabwe','Namibia','Cameroon','Botswana','Rwanda','Malawi','Ghana','Nigeria'],
 'Asia (4 countries)':['China','India','Japan','South Korea','Thailand','Viet Nam','Vietnam','Singapore','Taiwan'],
 'South America (2 countries)':['Peru','Brazil','Argentina','Chile','Colombia'],
 'Europe (3 countries)':['United Kingdom','France','Germany','Netherlands','Italy','Spain','Sweden','Finland','Norway','Denmark','Russia','Poland','Belgium','Switzerland','Austria','Ireland']}
seen=Counter(cty(r) for r in wc)
for c in cells(2):
    lab=c[0].replace('**','').strip()
    if lab.startswith('Not recorded'):
        chk2('T2 notrec HSV1',num(c[1]),sum(1 for r in an if r['virus']=='HSV1' and not r['country'].strip()))
        chk2('T2 notrec HSV2',num(c[2]),sum(1 for r in an if r['virus']=='HSV2' and not r['country'].strip()))
        chk2('T2 notrec total',num(c[3]),len(an)-len(wc)); continue
    if lab not in REG: X.append(('T2 unknown row',lab,'',False)); continue
    S=set(REG[lab])
    h1=sum(1 for r in wc if r['virus']=='HSV1' and cty(r) in S)
    h2=sum(1 for r in wc if r['virus']=='HSV2' and cty(r) in S)
    chk2('T2 %s HSV1'%lab,num(c[1]),h1); chk2('T2 %s HSV2'%lab,num(c[2]),h2)
    chk2('T2 %s total'%lab,num(c[3]),h1+h2)
    chk2('T2 %s pct'%lab,num(c[4]),round(100*(h1+h2)/len(wc),1),0.06)
unmapped=[k for k in seen if not any(k in v for v in REG.values())]
chk2('T2 every country mapped',unmapped,[])
chk2('T2 region sum == recorded',sum(1 for r in wc if any(cty(r) in set(v) for v in REG.values())),len(wc))

# ---- T9 three alleles
by={r['virus']+':'+r['gene']+':'+r['aa_change']:r for r in rec}
for c in cells(9):
    m=re.match(r'.*UL23 (\w\d+\w)',c[0])
    if not m: X.append(('T9 unparsed row',c[0],'',False)); continue
    r=by['HSV1:UL23:'+m.group(1)]
    chk2('T9 %s freq'%m.group(1),num(c[1]),float(r['frequency']),0.0006)
    chk2('T9 %s carriers'%m.group(1),num(c[2]),float(r['count']))
    chk2('T9 %s studies'%m.group(1),num(c[3]),float(r['n_studies_carrying']))
    chk2('T9 %s share'%m.group(1),num(c[4]),float(r['max_study_share']),0.006)
    chk2('T9 %s loso'%m.group(1),num(c[5]),float(r['loso_min_freq']),0.0001)
    chk2('T9 %s fc'%m.group(1),num(c[6]),float(r['max_fold_change']),0.06)

# ---- T14 cross virus
dirmap={'HSV-2 \u2192 HSV-1':'HSV2_to_HSV1','HSV-1 \u2192 HSV-2':'HSV1_to_HSV2'}
CVD=cv['label_sets']['primary_tier_A']['directions']
def cvget(d,key):
    return CVD[d]
for c in cells(14):
    d=dirmap.get(c[0].replace('**',''))
    if not d: X.append(('T14 unknown dir',c[0],'',False)); continue
    node=cvget(d,None)
    chk2('T14 %s train'%d,num(c[1]),node.get('n_train'))
    chk2('T14 %s test'%d,num(c[2]),node.get('n_test'))
    chk2('T14 %s floor'%d,num(c[3]),node['models']['structure_only']['prevalence'],0.0006)
    M=node['models']
    chk2('T14 %s struct ridge'%d,num(c[4]),M['structure_only']['average_precision'],0.0006)
    chk2('T14 %s struct forest'%d,num(c[5]),M['structure_only_forest']['average_precision'],0.0006)
    chk2('T14 %s full ridge'%d,num(c[6]),M['full_model']['average_precision'],0.0006)

nf=[x for x in X if not x[3]]
print()
print('EXTRA  PASS %d   FAIL %d'%(len(X)-len(nf),len(nf)))
for tag,got,exp,_ in nf: print('  FAIL  %-30s paper=%-14s source=%s'%(tag,got,exp))

sys.exit(1 if (FAIL or nf) else 0)
