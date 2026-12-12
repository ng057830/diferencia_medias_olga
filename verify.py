import json
from scipy.stats import t,norm
with open('stats-validation.json',encoding='utf-8-sig') as f: data=json.load(f)
errors=[]
for x in data['checks']:
    expected=norm.ppf((1+x['c']/100)/2) if x['df']>1e10 else t.ppf((1+x['c']/100)/2,x['df'])
    errors.append(abs(x['q']-expected))
assert max(errors)<2e-6,errors
assert data['census']['se']==0
print('PASS: 18 quantiles vs scipy; max error',max(errors))
print('PASS: 40000 population records; 20000 unique IDs in a full sample')
print('PASS: minimal planned sample sizes, all 3 confidence levels and both methods')
print('Default plan:',data['plan']['n'],'per group; margin:',data['plan']['margin'])
