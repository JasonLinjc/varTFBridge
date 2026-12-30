"""Conservative trait-label matching; preserve original label and EFO IDs."""
import re

ALIASES={
 'high_density_lipoprotein':['hdl cholesterol','hdl cholesterol direct','high density lipoprotein cholesterol','cholesterol in hdl','hdl c'],
 'low_density_lipoprotein':['ldl cholesterol','ldl direct','ldl cholesterol direct','ldl cholesterol calculated','direct ldl cholesterol','low density lipoprotein cholesterol','cholesterol in ldl','ldl c'],
 'cholesterol':['total cholesterol','total serum cholesterol'],
 'triglycerides':['triglyceride','total triglycerides','total triglyceride','triacylglycerol','total triglycerides in serum'],
 'apolipoprotein_a':['apolipoprotein a1','apolipoprotein a i','apolipoprotein a 1','apo a1','apoa1'],
 'apolipoprotein_b':['apob','apo b','apolipoprotein b 100','apolipoprotein b100'],
 'c_reactive_protein':['crp','high sensitivity c reactive protein'],
 'gamma_glutamyltransferase':['gamma glutamyl transferase','gamma glutamyl transpeptidase','ggt'],
 'red_cell_distribution_width':['red cell diameter width','red blood cell distribution width','erythrocyte distribution width','rdw','red blood cell distribution width coefficient of variation'],
 'red_blood_cell_count':['erythrocyte count','red cell count'],
 'hematocrit':['hematocrit percentage','hematocrit count','packed cell volume'],
 'white_blood_cell_count':['leukocyte count','white cell count','total white blood cell count'],
 'reticulocyte_percentage':['reticulocyte fraction of red cells','reticulocyte percent'],
 'high_light_scatter_reticulocyte_percentage':['high light scatter reticulocyte percentage of red cells','high light scatter reticulocyte fraction of red cells'],
 'mean_sphered_cell_volume':['mean spheric corpuscular volume'],
 'immature_reticulocyte_fraction':['immature fraction of reticulocytes'],
 'mean_corpuscular_volume':['mean cell volume'],
 'mean_corpuscular_hemoglobin_concentration':['mean cell hemoglobin concentration'],
 'mean_corpuscular_hemoglobin':['mean cell hemoglobin'],
 'platelet_crit':['plateletcrit','platelet hematocrit'],
 'hemoglobin':['hemoglobin concentration'],
 'height':['standing height','body height','adult height'],
 'weight':['body weight'],
 'urate':['uric acid','serum urate'],
 'insulin_like_growth_factor_1':['igf 1','igf1','insulin like growth factor i'],
 'glycated_haemoglobin_hba1c':['glycated hemoglobin','glycated hemoglobin hba1c','hba1c','hemoglobin a1c'],
 'pulse_rate':['resting heart rate','resting pulse rate'],
 'shbg':['sex hormone binding globulin'],
 'vitamin_d':['25 hydroxyvitamin d','25 hydroxyvitamin d3','25 hydroxy vitamin d','25ohd'],
 'body_mass_index':['bmi'], 'whradjbmi':['waist to hip ratio adjusted for bmi','waist hip ratio adjusted for body mass index'],
 'qtc_interval':['qt interval corrected for heart rate','corrected qt interval'],
 'maximum_ascending_aortic_diameter':['ascending aorta maximum diameter','maximum diameter of ascending aorta','ascending aortic maximum diameter'],
 'maximum_descending_aortic_diameter':['descending aorta maximum diameter','maximum diameter of descending aorta','descending aortic maximum diameter'],
}
CELL=['basophil','eosinophil','monocyte','neutrophil','lymphocyte']
for c in CELL:
    ALIASES[c+'_count']=[c+' absolute count',c+'s count',c+' number']
    ALIASES[c+'_percentage']=[c+' percent',c+'s percentage',c+' fraction of white cells',c+' percentage of white cells']
CHEM=set('alanine_aminotransferase albumin alkaline_phosphatase apolipoprotein_a apolipoprotein_b aspartate_aminotransferase c_reactive_protein calcium cholesterol creatinine cystatin_c direct_bilirubin gamma_glutamyltransferase glucose high_density_lipoprotein insulin_like_growth_factor_1 low_density_lipoprotein phosphate shbg total_bilirubin total_protein triglycerides urate urea vitamin_d'.split())

def norm(s):
    s=s.lower().replace('haem','hem').replace('neutrophill','neutrophil').replace('eosinophill','eosinophil').replace('basophill','basophil')
    s=re.sub(r'[^a-z0-9]+',' ',s)
    return ' '.join(s.split())

def match(text,t):
    s=text.lower()
    s=re.sub(r'\(ukb data field \d+\)','',s)
    # Preserve visits/transforms and sex in the raw label, and keep transformed matches identifiable.
    secondary=bool(re.search(r'inv.norm|inverse|adjusted by medication|automated reading|manual reading',s))
    s=re.sub(r'\((absolute count|percentage|percent),[^()]*(?:inv.norm|inverse)[^()]*\)',r' \1',s)
    s=re.sub(r'\s*\([^()]*(?:inv.norm|inverse)[^()]*\)\s*$', '',s)
    s=re.sub(r',\s*(?:inverse.rank normalized|(?:combined )?(?:automated|manual) reading).*$', '',s)
    s=s.replace('(erythrocyte)','').replace('(leukocyte)','').replace('(thrombocyte)','')
    s=norm(s).replace('red blood cell erythrocyte','red blood cell').replace('white blood cell leukocyte','white blood cell').replace('platelet thrombocyte','platelet')
    if t in CHEM:
        s=re.sub(r'^(?:serum |plasma |blood |circulating )','',s)
    s=re.sub(r' (levels?|measurements?)$','',s)
    hormone=re.fullmatch(r'(testosterone|oestradiol)_(male|female)',t)
    if hormone:
        hormone_name,sex=hormone.groups()
        sx={'female':'(?:female|females|women)','male':'(?:male|males|men)'}[sex]
        name='(?:oestradiol|estradiol)' if hormone_name=='oestradiol' else hormone_name
        return 'sex_specific_label' if re.fullmatch(f'(?:{name}(?: levels?)? (?:in )?{sx}|{sx} {name})',s) else ''
    choices={norm(t),*[norm(a) for a in ALIASES.get(t,[])]}
    if s in choices:return 'same_trait_modified_measurement' if secondary else 'same_trait_label'
    return ''
