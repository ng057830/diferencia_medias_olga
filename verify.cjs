const S=require('./stats.js');
const checks=[];for(const df of [2,5,20,58,200,Infinity])for(const c of [90,95,99])checks.push({df:Number.isFinite(df)?df:1e12,c,q:S.quantile((1+c/100)/2,df)});
const p=S.population(20261212),a=S.summary(p.A),b=S.summary(p.B);let random=S.rng(456),ids=S.sample(20000,20000,random);if(new Set(ids).size!==20000)throw Error('Duplicated IDs');
for(const method of ['welch','z'])for(const confidence of [90,95,99]){let plan=S.plan({method,confidence});let before=S.infer({n:plan.n-1,s:12,mean:0},{n:plan.n-1,s:15,mean:0},{method,confidence,sigmaA:12,sigmaB:15});if(plan.margin>3||before.margin<=3)throw Error('Plan not minimum');}
console.log(JSON.stringify({checks,population:{a,b},samplingUnique:new Set(ids).size,plan:S.plan(),census:S.infer(a,b,{sigmaA:a.sigma,sigmaB:b.sigma})}));
