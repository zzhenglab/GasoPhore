"""Optional live model selection. Supply an API model, a study question and a local memory file."""
import argparse

from gasophore.agent import openai_policy,research

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("question");parser.add_argument("--model",required=True)
    parser.add_argument("--memory",required=True);parser.add_argument("--name",default="study");parser.add_argument("--steps",type=int,default=5)
    args=parser.parse_args()
    history=research(args.question,decide=openai_policy(args.model),memory=args.memory,name=args.name,max_steps=args.steps)
    for step in history:
        print(step["action"],step["hypothesis"],step["revision"],sep="\n")
