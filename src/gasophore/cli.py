"""Command-line entry points for the released instruments and optional live research sessions."""
import argparse
import json

from .dataset import data_directory
from .instruments import catalog, run_skill


def main():
    parser=argparse.ArgumentParser(prog="gasophore")
    parser.add_argument("--data",help="Directory containing the released scientific tables")
    sub=parser.add_subparsers(dest="command",required=True)
    sub.add_parser("skills",help="List executable scientific actions")
    call=sub.add_parser("skill",help="Invoke one action with a JSON object")
    call.add_argument("name",choices=catalog());call.add_argument("arguments",nargs="?",default="{}")
    call.add_argument("--cache",help="Optional SQLite result cache")
    native=sub.add_parser("gcmc",help="Prepare a registered simulation and optionally run RASPA 3.0.24")
    native.add_argument("material");native.add_argument("gas",choices=("NO","CO","H2S"))
    native.add_argument("pressure_Pa",type=int,choices=(30000,100000));native.add_argument("destination")
    native.add_argument("--seed",type=int);native.add_argument("--engine",help="Execute the prepared simulation with this RASPA binary")
    live=sub.add_parser("research",help="Run a live API-backed research session")
    live.add_argument("--engine",help="Enable model-selected RASPA runs with this local executable")
    live.add_argument("question");live.add_argument("--model",required=True);live.add_argument("--memory",required=True)
    live.add_argument("--name",default="study");live.add_argument("--steps",type=int,default=5)
    args=parser.parse_args()
    if args.command=="skills": value=catalog()
    elif args.command=="skill":value=run_skill(args.name,json.loads(args.arguments),data=args.data,cache=args.cache)
    elif args.command=="gcmc":
        from .gcmc import execute,prepare
        path=prepare(args.material,args.gas,args.pressure_Pa,args.destination,seed=args.seed,data=args.data)
        value=execute(path,args.engine) if args.engine else {"prepared":str(path)}
    else:
        from .agent import openai_policy,research
        value=research(args.question,decide=openai_policy(args.model),memory=args.memory,name=args.name,max_steps=args.steps,data=args.data,engine=args.engine)
    print(json.dumps(value,indent=2,ensure_ascii=True,allow_nan=False))


if __name__=="__main__":
    main()
