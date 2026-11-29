"""Registered pore-acquisition policy, candidate view and matched numerical baselines."""
import numpy as np
from scipy.special import ndtr

KEYS=("pld","lcd","pv","density","probeArea")
RADII=[1.35,2.40]

def features(rows):
    ids=list(rows);x=np.array([[rows[k]["x"][v] for v in KEYS] for k in ids],dtype=float)
    pld,lcd,pv,density,area=x.T
    def weight(r):return (1/(1+np.exp(np.clip(-(pld-2*r)/.8,-60,60))))*np.clip(1-2*r/np.maximum(lcd,1e-6),0,1)**2
    mu=np.clip(pv*density,0,1)*(weight(RADII[0])-weight(RADII[1]));x[:,-1]=np.log1p(x[:,-1])
    x=(x-x.mean(0))/np.maximum(x.std(0),1e-8);d=((x[:,None,:]-x[None,:,:])**2).sum(2);return ids,mu,d


def policy(rows,known,which):
    ids,mu,dist=features(rows);I=np.array([ids.index(k) for k in known]);remaining=[i for i,k in enumerate(ids) if k not in known]
    if which=="proxy":values=mu
    elif which=="diversity":values=dist[:,I].min(axis=1)
    else:
        K=.20**2*np.exp(-dist/(2*1.40**2));valid=[(ids.index(k),v) for k,v in known.items() if v is not None]
        if not valid:return ids[max(remaining,key=lambda i:(mu[i],-i))]
        I=np.array([i for i,v in valid]);y=np.array([v for i,v in valid]);cross=K[:,I];inverse=np.linalg.inv(K[np.ix_(I,I)]+np.eye(len(I))*.025**2)
        pred=mu+cross@inverse@(y-mu[I]);sd=np.sqrt(np.maximum(np.diag(K)-(cross@inverse*cross).sum(1),1e-16));z=(pred-max(y))/sd
        values=(pred-max(y))*ndtr(z)+sd*np.exp(-.5*z*z)/np.sqrt(2*np.pi)
    return ids[max(remaining,key=lambda i:(values[i],-i))]


def decision_view(rows,observed,remaining,state,n):
    view=dict(objective="Select one untested dry crystal to maximize small-minus-large hard-sphere through-channel volume fraction. Radii are 1.35 and 2.40 angstrom. The independent reference will require agreement with a finer grid. Eight acquisitions in total; only the best qualified score counts. Revise your physical interpretation if the observations contradict it.",
        budget=n+1,eligible=remaining,features={k:{"class":v["family"],**{n:round(x,4) for n,x in v["x"].items()}} for k,v in rows.items()},
        units="PLD and LCD in angstrom, density g/cm3, pv cm3/g, probeArea m2/g. Measurements are [connected volume fraction, winding rank] by increasing radius.",
        measured={k:v.get("by_radius") for k,v in observed.items()},memory=[s["choice"] for s in state["steps"]][-3:])
    properties=dict(candidate=dict(type="string",enum=remaining),explanation=dict(type="string"),rival=dict(type="string"),reversal=dict(type="string"))
    schema=dict(type="object",additionalProperties=False,properties=properties,required=list(properties))
    return view,schema
