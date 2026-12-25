// Dynamic Gauss-Seidel solver for MARTIN: a JavaScript port of R/solver.R in martin-r.
// Tuning: the exchange rate's response to interest rates is cut by 20% (a judgement).
// Four inflation and unemployment coefficients are then set to match the inflation
// response in Hauser (March 2025, Graph 17) and to give at least +0.55ppt on inflation
// after a 10% fall in the exchange rate (a judgement; RDP 2019-07 has 0.39), starting from
// a weighted fit to the RBA's published responses (Bulletin April 2025; RDP 2026-07;
// RDP 2019-07). Unemployment is also pulled back to trend from the start, which the
// estimated model only switches on in 2031.
// Each term is (tuned - estimated) for one equation, applied to deviations from
// baseline, so the baseline itself is unchanged.
const TUNE={
  // 20% off the immediate and lagged effects of the two-year yield gap
  RTWI:(S,t)=>.2*(.05*(S.WR2SP[t]-S.WR2SP[t-1])+.035*.215630801378328*S.WR2SP[t-1]),
  // persistence of trimmed mean inflation: 0.234 -> 0.56;
  // pull back to the level implied by costs: -0.0325 -> -0.0245; unemployment gap: -0.00077 -> -0.00135
  PTM:(S,t)=>(.56-.233900496766589)*(Math.log(S.PTM[t-1]/S.PTM[t-2])-S.PI_E[t-1]/400)
    +(.03245049482545-.0245)*(Math.log(S.PEX[t-1])-.775168755391828*Math.log(S.NULCBS[t-1])-(1-.775168755391828)*Math.log(S.PMCG[t-1]))
    +(.00076769965398355-.00135)*S.LURGAP[t],
  // persistence of changes in unemployment: about -0.11 (varies) -> 0.26
  LUR:(S,t)=>(.26-S.LOKLAG[t])*(S.LUR[t-1]-S.LUR[t-2])
    -.025*(1-S.LUR_DUM[t])*(S.LUR[t-1]-S.TLUR[t-1])
};
function makeEngine(M){
  const N=M.n,vars=M.eqs.map(e=>e.v);
  const full=x=>Array.isArray(x)?Float64Array.from(x):new Float64Array(N).fill(x);
  const data={},af={};
  for(const k in M.data)data[k]=full(M.data[k]);
  for(const k in M.af)af[k]=full(M.af[k]);
  const qi=(y,q)=>(y-M.start[0])*4+(q-M.start[1]);
  const clone=d=>{const o={};for(const k in d)o[k]=d[k].slice();return o};
  // hold: {VAR: Uint8Array(N)}, 1 = keep the value already in d for that quarter
  function solve(d0,from,to,hold={},tb=null,tol=1e-10,maxIter=1000){
    const S=clone(d0);let converged=true;
    for(let t=from;t<=to;t++){
      let delta=1;
      for(let it=0;it<maxIter&&delta>=tol;it++){
        delta=0;
        for(const e of M.eqs){
          const h=hold[e.v];if(h&&h[t])continue;
          const x=S[e.v],a=af[e.v],k=tb&&TUNE[e.v],r=e.f(S,t)+(a?a[t]:0)+(k?k(S,t)-k(tb,t):0);let y;
          switch(e.k){
            case"dlog":y=x[t-1]*Math.exp(r);break;
            case"d":y=x[t-1]+r;break;
            case"log":y=Math.exp(r);break;
            case"dlog_minus":{const m=S[e.m];y=m[t]+(x[t-1]-m[t-1])*Math.exp(r);break}
            default:y=r;
          }
          const c=Math.abs(y-x[t])/Math.max(Math.abs(x[t]),1);
          if(!(c<=delta))delta=Number.isFinite(c)?c:1;
          x[t]=y;
        }
      }
      if(!(delta<tol)){converged=false;break}
    }
    return{S,converged};
  }
  const bases={};
  function baseline(t0,H){
    const key=t0+"/"+H;
    return bases[key]||(bases[key]=solve(data,t0,t0+H).S);
  }
  // r* and public demand are held at baseline, as in martin-r's validated IRFs
  const HELD=["RSTAR","GC","GI"];
  // path[i]: deviation in quarter i (points or %), or null = endogenous
  // tuned: apply TUNE; otherwise the model exactly as estimated in martin-r
  function run({v,unit,path,t0,H,tuned=false}){
    const b=baseline(t0,H),d=clone(b),hold={};
    for(const h of HELD)hold[h]=new Uint8Array(N).fill(1);
    if(!hold[v])hold[v]=new Uint8Array(N);
    path.forEach((x,i)=>{
      if(x==null||i>H)return;
      const t=t0+i;hold[v][t]=1;
      d[v][t]=unit==="ppt"?b[v][t]+x:b[v][t]*(1+x/100);
    });
    const r=solve(d,t0,t0+H,hold,tuned?b:null);
    return{b,s:r.S,converged:r.converged,t0,H,hold};
  }
  const yoy=(x,t)=>(x[t]/x[t-4]-1)*100;
  function irf(r,v,mode){
    const o=[];
    for(let t=r.t0;t<=r.t0+r.H;t++){
      const a=r.s[v],b=r.b[v];
      o.push(mode==="ppt"?a[t]-b[t]:mode==="yoy"?yoy(a,t)-yoy(b,t):(a[t]/b[t]-1)*100);
    }
    return o;
  }
  return{run,irf,baseline,qi,vars,data};
}
if(typeof module!=="undefined")module.exports=makeEngine;
