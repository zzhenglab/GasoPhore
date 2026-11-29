"""Bounded research sessions with tool selection, persistent evidence and independent numerical instruments."""
import json
from pathlib import Path
import sqlite3

from .instruments import catalog, run_skill


def _connect(path):
    db=sqlite3.connect(path,timeout=30)
    db.execute("CREATE TABLE IF NOT EXISTS research (name TEXT PRIMARY KEY, question TEXT NOT NULL)")
    db.execute("CREATE TABLE IF NOT EXISTS decisions (name TEXT, step INTEGER, entry TEXT, PRIMARY KEY(name,step))")
    return db


def research(question, *, decide, memory, name="study", max_steps=5, data=None, engine=None):
    """Call a policy with visible evidence. The executor computes each observation and persists revisions."""
    if not name.strip() or not question.strip() or not 1<=max_steps<=24:
        raise ValueError("Supply a study, a question and a budget of one to 24 steps.")
    path=Path(memory)
    path.parent.mkdir(parents=True,exist_ok=True)
    db=_connect(path)
    try:
        with db:
            db.execute("INSERT OR IGNORE INTO research VALUES (?,?)",(name,question))
            if db.execute("SELECT question FROM research WHERE name=?",(name,)).fetchone()[0]!=question:
                raise ValueError("This session name belongs to another question.")
        history=[json.loads(r[0]) for r in db.execute("SELECT entry FROM decisions WHERE name=? ORDER BY step",(name,))]
        while len(history)<max_steps and (not history or history[-1]["action"]!="finish"):
            proposal=decide({"question":question,"skills":catalog(engine),"remaining_steps":max_steps-len(history),"history":history})
            if set(proposal)!={"hypothesis","action","arguments","reason","revision"} or not all(
                    isinstance(proposal[k],str) and proposal[k].strip() for k in ("hypothesis","reason","revision")):
                raise ValueError("A decision must state the hypothesis, action, rationale and revision.")
            action=proposal["action"]
            if action=="finish":
                if not history or proposal["arguments"]!={}:
                    raise ValueError("Closing a study requires returned evidence and empty arguments.")
                observation={"basis":"model interpretation","evidence_steps":len(history)}
            else:
                observation=run_skill(action,proposal["arguments"],data=data,engine=engine,cache=path.parent/(path.name+".cache.sqlite"))
            entry={**proposal,"observation":observation}
            with db:
                db.execute("INSERT INTO decisions VALUES (?,?,?)",(name,len(history)+1,json.dumps(entry,allow_nan=False)))
            history.append(entry)
        return history
    finally:
        db.close()


def openai_policy(model):
    """Optional live model adapter. Credentials are read by the provider SDK."""
    from openai import OpenAI
    client=OpenAI()
    schema={"type":"object","additionalProperties":False,"properties":{
        "hypothesis":{"type":"string"},"action":{"type":"string"},
        "arguments_json":{"type":"string"},"reason":{"type":"string"},"revision":{"type":"string"}},
        "required":["hypothesis","action","arguments_json","reason","revision"]}
    def decide(view):
        response=client.responses.create(model=model,store=False,
            instructions=("Act as a materials-chemistry researcher. Select a skill using its specified inputs. "
                          "Supply arguments_json as a JSON object. Use returned evidence to revise the hypothesis. "
                          "Identify assumed conditions, unavailable measurements and an experiment that would distinguish explanations. "
                          "Close with finish when the evidence answers the question or identifies the remaining measurement."),
            input=json.dumps(view,allow_nan=False),text={"format":{"type":"json_schema","name":"research_action","strict":True,
                    "schema":{**schema,"properties":{**schema["properties"],"action":{"type":"string","enum":[*view["skills"],"finish"]}}}}})
        choice=json.loads(response.output_text)
        choice["arguments"]=json.loads(choice.pop("arguments_json"))
        return choice
    return decide
