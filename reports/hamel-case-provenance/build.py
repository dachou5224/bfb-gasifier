"""由人工看原页转录的表值生成逐字段证据与旧 JSON 审计；不修改模型数据。"""
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
PDF = 'docs/_2001_VDI-Dis._Mathematische Modellierung und experimentelle Untersuchung der Vergasung verschiedener fester Brennstoffe.pdf'

def write(name, value):
    (OUT / name).write_text(json.dumps(value, ensure_ascii=False, indent=2) + '\n')

def jsonl(name, rows):
    (OUT / name).write_text(''.join(json.dumps(r, ensure_ascii=False) + '\n' for r in rows))

# 每行顺序与原表列相同；数值在页面图像上读取，非由旧 JSON 填充。
TABLES = [
 ('7.1',74,128,'left','HTW', ['1','2','3'], {
 'fuel':['Rhein. Braunk.']*3,'pressure':[2.5,2.5,1.0], 'feed':[3377.4,6858.9,25769],
 'agent':['Luft/Dampf','O2/Dampf','O2/Dampf'],'lambda':[.337,.268,.238], 'recycle':[True]*3,
 'water':[16.9,15.8,12.4], 'ash':[11.41,8.31,12.1], 'vm':[53.42,52.7,53.38],
 'C':[61.5,62.9,61.1], 'H':[4.1,4.03,4.4], 'O':[21.8,23.3,20.7], 'N':[.68,.88,.7], 'S':[.51,.58,1.0]}),
 ('7.2',76,133,'right','VTT_P',list(map(str,range(1,9))),{
 'fuel':['Rhein. Braunk.']*4+['Finn. Torf']*4,'pressure':[.5,.5,.5,.7,.5,.5,.5,.5],
 'feed':[46.9,41.4,41.4,49.,68.8,65.5,61.6,63.7], 'primary':[51.8,51.6,51.4,62.2,43.8,60.7,53.3,48.1],
 'secondary':[30.1,37.5,46.5,42.8,49.5,21.9,31.9,46.9], 'steam':[6.8,9.,6.8,11.3,None,15.5,5.4,None],
 'lambda':[.33,.40,.44,.41,.31,.29,.32,.37], 'recycle':[False,True,True,True,False,False,False,False],
 'water':[11.8,11.7,11.9,11.8,16.1,14.8,15.9,18.5], 'ash':[4.3]*8, 'vm':[53.0]*4+[68.4]*4,
 'C':[63.8]*4+[54.5]*4,'H':[4.6]*4+[5.6]*4,'O':[26.2]*4+[33.6]*4,'N':[.8]*4+[1.8]*4,'S':[.3]*4+[.25]*4}),
 ('7.2',77,134,'left','VTT_P',list(map(str,range(9,16))),{
 'fuel':['Finn. Torf']*5+['Sägemehl']*2,'pressure':[.7,1.,.5,.4,.5,.4,.4], 'feed':[76.3,62.5,45.,26.5,50.2,42.8,40.],
 'primary':[62.7,65.2,51.4,38.9,47.,39.1,37.6], 'secondary':[35.7,34.,27.7,10.4,41.6,11.6,22.3],
 'steam':[18.7,27.,6.5,7.9,7.6,2.9,12.8], 'lambda':[.30,.29,.40,.43,.41,.28,.39],
 'recycle':[False,False,True,True,True,False,False], 'water':[16.2,15.5,15.7,16.,16.1,11.3,5.9],
 'ash':[4.3]*5+[.2]*2,'vm':[68.4]*5+[83.]*2,'C':[54.5]*5+[50.2]*2,'H':[5.6]*5+[6.1]*2,
 'O':[33.6]*5+[43.4]*2,'N':[1.8]*5+[.1]*2,'S':[.25]*5+[0.]*2}),
 ('7.3',79,139,'right','VTT_A',list('ABCDE'),{
 'fuel':['Finn. Torf']*5,'pressure':[.1]*5,'feed':[11.2,10.3,11.7,10.7,9.8], 'primary':[12.5,10.4,12.5,12.9,13.],
 'secondary':[None,1.1,3.5,None,None],'steam':[None]*5,'lambda':[.26,.25,.32,.26,.29],
 'recycle':[False,False,False,True,True],'water':[15.2,10.7,15.2,8.4,8.4], 'ash':[5.2]*5,'vm':[68.4]*5,
 'C':[54.3]*5,'H':[5.7]*5,'O':[33.1]*5,'N':[1.5]*5,'S':[.2]*5}),
 ('7.4',81,143,'right','WSV400',list('ABCDEF'),{
 'fuel':['Holz']*6,'pressure':[.1]*6,'feed':[35.2,44.4,38.8,34.5,31.1,33.5], 'primary':[50]*6,
 'secondary':[None]*6,'steam':[None]*6,'lambda':[.4532,.35,.40,.45,.50,.45], 'recycle':[False]*6,
 'water':[27.3,25.82,25.82,25.82,25.82,22.8],'ash':[6.34]*5+[.23],'vm':[93.62]*5+[93.05],
 'C':[46.27]*5+[51.85],'H':[5.94]*5+[6.15],'O':[41.01]*5+[4.16],'N':[.4]*5+[.14],'S':[.01]*6})]

SPECS = {'pressure':('pressure_Pa','MPa','Pa',1e6), 'feed':('fuel_mass_flow','kg/h','kg/s',1/3600),
 'primary':('primary_air_volume_flow','m3(VN)/h','m3(VN)/s',1/3600), 'secondary':('secondary_air_volume_flow','m3(VN)/h','m3(VN)/s',1/3600),
 'steam':('steam_mass_flow','kg/h','kg/s',1/3600),'lambda':('lambda_o2','1','1',1), 'recycle':('recirculation','1','1',1),
 'water':('moisture_mass_fraction','Gew.-%','kg/kg',.01),'ash':('ash_mass_fraction_wf','Gew.-%','kg/kg',.01),
 'vm':('volatiles_mass_fraction_waf','Gew.-%','kg/kg',.01), 'fuel':('fuel_name','text','text',1), 'agent':('gasifying_agent','text','text',1)}
for e,n in [('C','carbon'),('H','hydrogen'),('O','oxygen'),('N','nitrogen'),('S','sulfur')]:
    SPECS[e]=(n+'_mass_fraction_wf','Gew.-%','kg/kg',.01)
LABELS={'fuel':'Brennstoff','pressure':'Druck','feed':'kg/h','primary':'Primärluft','secondary':'Sekundärluft','steam':'Dampf',
 'lambda':'Rezirkulation','recycle':'Rezirkulation','water':'Wasser','ash':'Asche (wf)','vm':'Flüchtige (waf)',
 'C':'C(wf)','H':'H (wf)','O':'O (wf)','N':'N (wf)','S':'S(wf)','agent':'Vergasungsmit'}
records=[]
lookup={}
for table,page,printed,side,plant,ids,rows in TABLES:
    text=(ROOT/f'refs/hamel/pages/{page:03}.txt').read_text()
    text=text[text.index('Simulation Nr.'): ]
    for col,case in enumerate(ids):
        data={}; provenance={}; fields={}
        for key,values in rows.items():
            field,rawunit,unit,factor=SPECS[key]; raw=values[col]
            value=raw if isinstance(raw,(str,bool)) or raw is None else raw*factor
            # OCR 表格丢失空格和上下标；保留所在行附近原始连续文本，列号消除匹配歧义。
            needle=LABELS[key]
            start=text.find(needle)
            if start<0:
                needle={'H':'H(wf)','O':'O(wf)','N':'N(wf)','S':'S (wf)','C':'C (wf)'}.get(key,needle)
                start=text.find(needle)
            assert start>=0,(page,key)
            quote=text[max(0,start-100):start+250]
            prov={'file_path':f'refs/hamel/pages/{page:03}.txt','quote':quote,'page':page,'original_pdf_path':PDF,
                  'original_pdf_page':page,'printed_page':printed,'side':side,'table':table,'row':key,'column_case':case,
                  'column_ordinal':col+1,'image_path':f'refs/hamel/pages/{page:03}.png','visual_checked':True}
            data[field]=value
            provenance[field]=prov
            fields[field]={'raw_value':raw,'raw_symbol':'-' if raw is None else None,'raw_unit':rawunit,'unit':unit,
                'conversion':f'value = raw_value * {factor!r}' if isinstance(raw,(float,int)) and not isinstance(raw,bool) else 'identity',
                'basis':'waf' if key=='vm' else 'wf' if key in ['ash','C','H','O','N','S'] else 'received' if key=='water' else None,
                'missing_reason':'表内短横，保留原符号；未统一推断为零' if raw is None else None}
        rec={'record_id':plant+':'+case,'plant':plant,'simulation_id':case,'data':data,'provenance':provenance,'fields':fields}
        records.append(rec);lookup[rec['record_id']]=rec

# 装置正文的直接数值；全系统高度与反应器高度分别命名。
GEOMETRY=[('HTW:1',72,125,'right',{'bed_diameter_m':(.6,'0,6 m'),'expanded_bed_height_m':(6.,'etwa 6 m'), 'height_to_cyclone_line_m':(14.5,'14,5 m'),'design_dry_fuel_kg_s':(6500/3600,'6,5 Tonnen')}),
 ('HTW:2',72,125,'right',{'bed_diameter_m':(.6,'0,6 m'),'expanded_bed_height_m':(6.,'etwa 6 m'),'height_to_cyclone_line_m':(14.5,'14,5 m'),'design_dry_fuel_kg_s':(6500/3600,'6,5 Tonnen')}),
 ('HTW:3',73,127,'right',{'bed_diameter_m':(2.75,'2,75 m'),'reactor_height_m':(23.,'23 m'),'design_dry_fuel_max_kg_s':(30000/3600,'30 t/h')}),
 ('VTT_P',76,132,'left',{'bed_diameter_m':(.15,'0,15 m'),'freeboard_diameter_m':(.25,'0,25 m')}),
 ('VTT_P',76,133,'right',{'plant_height_m':(3.5,'samtanlagenhöhe beträgt 3,5 m'),'cyclone_model_cells':(2,'mit zwei Zellen')}),
 ('VTT_A',79,139,'right',{'bed_diameter_m':(.158,'0,158 m'),'plant_height_m':(3.65,'3,65 m'),'secondary_air_height_m':(.8,'800 mm')}),
 ('WSV400',81,142,'left',{'bed_diameter_m':(.4,'0,4 m'),'freeboard_diameter_m':(.6,'0,6 m'),'reactor_height_m':(3.,'3,0 m'),'design_power_W':(100000,'100 kW')}),
 ('WSV400',81,143,'right',{'fuel_feed_height_m':(.2,'200 mm')})]
for target,page,printed,side,values in GEOMETRY:
    text=(ROOT/f'refs/hamel/pages/{page:03}.txt').read_text()
    for rec in records:
        if rec['record_id']!=target and rec['plant']!=target:continue
        for field,(value,needle) in values.items():
            pos=text.index(needle);quote=text[max(0,pos-90):pos+len(needle)+100]
            rec['data'][field]=value
            rec['provenance'][field]={'file_path':f'refs/hamel/pages/{page:03}.txt','quote':quote,'page':page,'original_pdf_path':PDF,'original_pdf_page':page,'printed_page':printed,'side':side,'section':'7.1','image_path':f'refs/hamel/pages/{page:03}.png','visual_checked':True}
            rec['fields'][field]={'raw_phrase':needle,'unit':'1' if field.endswith('cells') else 'W' if field.endswith('_W') else 'kg/s' if 'kg_s' in field else 'm','conversion':'100 kW * 1000' if field=='design_power_W' else '6500 kg/h / 3600' if field=='design_dry_fuel_kg_s' else '30000 kg/h / 3600' if field=='design_dry_fuel_max_kg_s' else '800 mm / 1000' if field=='secondary_air_height_m' else '200 mm / 1000' if field=='fuel_feed_height_m' else 'identity'}
jsonl('hamel_records.jsonl',records)
write('hamel_records.json',records)

# 对旧文件每一个物理字段／叶子建账。未匹配项明确未核实，不因 source 字样自动通过。
legacy=ROOT/'data/validation_cases.json'
old=json.loads(legacy.read_text())
ALIASES={'pressure_MPa':('pressure_Pa',1e6),'pressure':('pressure_Pa',1),'feed_rate_kg_h':('fuel_mass_flow',1/3600),
 'moisture_wt_pct':('moisture_mass_fraction',.01),'ash_dry_wt_pct':('ash_mass_fraction_wf',.01),'VM_daf_pct':('volatiles_mass_fraction_waf',.01),
 'ER':('lambda_o2',1),'primary_air_Nm3_h':('primary_air_volume_flow',1/3600),'secondary_air_Nm3_h':('secondary_air_volume_flow',1/3600),
 'steam_feed_kg_h':('steam_mass_flow',1/3600),'bed_diameter_m':('bed_diameter_m',1),'diameter_m':('bed_diameter_m',1),
 'freeboard_diameter_m':('freeboard_diameter_m',1),'fuel_inlet_mm_above_nozzle':('fuel_feed_height_m',.001),
 'secondary_air_port_mm_above_nozzle':('secondary_air_height_m',.001),'recirculation':('recirculation',1)}
for e,n in [('C','carbon'),('H','hydrogen'),('O','oxygen'),('N','nitrogen'),('S','sulfur')]:ALIASES[e]=(n+'_mass_fraction_wf',.01)

def walk(obj,path=''):
    if isinstance(obj,dict):
        for k,v in obj.items():yield from walk(v,path+'/'+k)
    elif isinstance(obj,list):
        for i,v in enumerate(obj):yield from walk(v,path+'/'+str(i))
    else:yield path,obj

def compare(file,path,value,rec,field=None,factor=1,prior=None):
    row={'file_path':file,'json_pointer':path,'old_value':value,'record_id':rec['record_id'] if rec else None,'status':'unverified','prior_status':prior}
    if value is None or isinstance(value,str) and value.startswith('__'):row['status']='missing_or_placeholder'
    if field and rec and field in rec['data'] and isinstance(value,(int,float,bool)):
        expected=rec['data'][field]; actual=value if isinstance(value,bool) else value*factor
        row.update(canonical_field=field,normalized_old_value=actual,source_value=expected,provenance=rec['provenance'][field])
        row['status']='source_dash' if expected is None else 'consistent' if (actual==expected if isinstance(expected,bool) else isinstance(expected,(float,int)) and math.isclose(actual,expected,rel_tol=1e-9,abs_tol=1e-12)) else 'conflict'
        if rec['record_id']=='WSV400:F' and field=='oxygen_mass_fraction_wf' and math.isclose(actual,.416):row.update(status='adr_override',decision='ADR 0003：印刷 4.16%，裁定使用 41.6%；不是直接转录一致')
    return row

audit=[]
for case,obj in old.items():
    if not case.startswith('CASE_'):continue
    group='HTW' if case.startswith('CASE_HTW') else 'VTT_P' if 'PRESSURIZED' in case else 'VTT_A' if 'ATMOSPHERIC' in case else 'WSV400'
    rec=lookup[group+':'+obj['hamel_simulation_id']]
    for path,value in walk(obj,'/'+case):
        alias=ALIASES.get(path.rsplit('/',1)[-1]) if '/inputs/' in path else None
        if path.endswith(('/height_m','/total_height_m')) and '/reactor/' in path:
            alias=('height_to_cyclone_line_m' if group=='HTW' and rec['simulation_id']!='3' else 'reactor_height_m' if group in ['HTW','WSV400'] else 'plant_height_m',1)
        audit.append(compare(str(legacy.relative_to(ROOT)),path,value,rec,*(alias or (None,1))))
for file,group in [('data/cases/vtt_pressurized.json','VTT_P'),('data/cases/wsv400.json','WSV400')]:
    d=json.loads((ROOT/file).read_text())
    for path,value in walk(d):
        if not path.endswith('/value'):continue
        parts=path.split('/'); node=d
        for p in parts[1:-1]:node=node[p]
        field=parts[-2];rec=None;factor=1
        if parts[1]=='cases':rec=lookup[group+':'+parts[2]]
        elif parts[1]=='shared':rec=next(r for r in records if r['plant']==group)
        elif parts[1]=='fuels':
            key=parts[2];case='1' if key=='rhein_braunkohle' else '5' if key=='finn_torf' else '14' if key=='saegemehl' else 'A' if key=='holz_ae' else 'F';rec=lookup[group+':'+case]
        field={'pressure':'pressure_Pa','bed_diameter':'bed_diameter_m','freeboard_diameter':'freeboard_diameter_m','plant_height':'plant_height_m','cyclone_cell_count':'cyclone_model_cells','thermal_design_power':'design_power_W','fuel_feed_height':'fuel_feed_height_m','reactor_height':'reactor_height_m'}.get(field,field)
        if node.get('unit')=='m3(VN)/h':factor=1/3600
        row=compare(file,path,value,rec,field,factor,node.get('status'))
        if node.get('status')=='cited':row.update(status='cited_not_rechecked',claimed_source=node.get('cited_source',node.get('source')))
        if node.get('status')=='derived' and ('解释性选择' in node.get('source','') or 'ADR' in node.get('source','')) and row['status'] in ['unverified','conflict']:
            row.update(status='decision_not_rechecked',claimed_source=node.get('source'))
        audit.append(row)
for row in audit:
    if row['status']=='unverified' and isinstance(row['old_value'],str):
        row['status']='text_not_rechecked'
jsonl('legacy_field_audit.jsonl',audit)
conflicts=json.loads(json.dumps([r for r in audit if r['status'] in ['conflict','adr_override']]))
for row in conflicts:
    row['provenance'].pop('quote',None)
write('conflicts.json',conflicts)
write('unverified.json',[r for r in audit if r['status'] not in ['consistent','conflict','adr_override']])
write('summary.json',{'source_records':len(records),'source_fields':sum(len(r['data']) for r in records),'legacy_fields':len(audit),'status_counts':dict(Counter(r['status'] for r in audit))})
write('schema.json',{'scope':'Hamel 第7章既有 HTW 与类HTW BFB 数据审计；表7.1–7.4全部29工况','record_key':['plant','simulation_id'],
 'units':{k:{'field':v[0],'raw_unit':v[1],'target_unit':v[2],'factor':v[3]} for k,v in SPECS.items()},'missing':'null + 原始短横；不默认为零',
 'deduplication':'表7.2续表不另算装置；同表同列燃料合并单元格分配给各工况，保留列号',
 'evidence':'每个非空 data 字段对应 provenance；原页图像为数值依据，quote为既有OCR连续原文；文本匹配不证明数值或列归属',
 'excluded':'模型写回、验收判据调整、重新数字化整幅曲线、外部文献补充值和ADR重新裁定'})
paths=[legacy,ROOT/'data/cases/vtt_pressurized.json',ROOT/'data/cases/wsv400.json',ROOT/PDF]
for n in [72,73,74,76,77,79,81]:paths += [ROOT/f'refs/hamel/pages/{n:03}.{ext}' for ext in ['txt','png']]
write('manifest.json',[{'file_path':str(p.relative_to(ROOT)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'bytes':p.stat().st_size} for p in paths])
print((OUT/'summary.json').read_text())
