"""Check publication denominators, model identities, numerical controls and replay scoring."""
import csv
from hashlib import sha256
import io
import json
import math
from collections import Counter
from statistics import mean, stdev
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from zipfile import ZipFile

from gasophore.agent import research
from gasophore.dataset import data_directory,indices,inventory,read_reference,read_table
from gasophore.evaluation import numerical_replay,replay
from gasophore.gcmc import prepare
from gasophore.instruments import run_skill


class ReleaseTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=data_directory()
        cls.hosts,cls.rows=indices(cls.data)

    def test_published_denominators(self):
        self.assertEqual((len(self.hosts),len(self.rows)),(1611,9582))
        self.assertEqual(sum(r["family"]=="MOF" for r in self.hosts.values()),810)
        for pressure,returns,admitted,precise in [(30000,4749,1581,1404),(100000,4754,1530,1467)]:
            grouped={}
            n=0
            for (h,g,p,t),r in self.rows.items():
                if p!=pressure or r["in_v1_0_0_snapshot"]!="True":
                    continue
                n+=1
                if r["chemically_admitted"]=="True":
                    grouped.setdefault(h,[]).append(r["precision_pass"]=="True")
            self.assertEqual((n,sum(len(s)==3 for s in grouped.values()),sum(len(s)==3 and all(s) for s in grouped.values())),
                             (returns,admitted,precise))

    def test_current_census_and_native_blocks(self):
        census=read_reference(self.data,"inventory-census.json")
        self.assertEqual(census["v1_0_0_returns"],9503)
        self.assertEqual(census["registered"],len(self.rows))
        self.assertEqual(census["native_returns"],sum(r["native_status"]=="returned" for r in self.rows.values()))
        for pressure,summary in census["pressures_Pa"].items():
            rows=[r for r in self.rows.values() if r["pressure_Pa"]==pressure]
            self.assertEqual(len(rows),summary["registered"])
            admitted={}
            for gas,counts in summary["by_gas"].items():
                self.assertEqual(Counter(r["native_status"] for r in rows if r["gas"]==gas),counts)
            for r in rows:
                blocks=[r[f"block_{i}_mmol_g"] for i in range(1,6)]
                limits=[float(v) for v in r["timeout_limits_s"].split("|") if v]
                self.assertEqual(len(limits),int(r["timeout_attempts"]))
                self.assertTrue(all(v > 0 for v in limits))
                if r["native_status"]=="failed":
                    self.assertTrue(limits)
                if r["native_status"]!="returned":
                    self.assertTrue(all(v=="" for v in blocks))
                    self.assertEqual(r["absolute_loading_mmol_g"],"")
                    continue
                values=list(map(float,blocks))
                self.assertTrue(all(math.isfinite(v) for v in values))
                self.assertTrue(math.isclose(mean(values),float(r["absolute_loading_mmol_g"]),rel_tol=3e-6,abs_tol=1e-10))
                error=2.776*stdev(values)/math.sqrt(5)
                self.assertTrue(math.isclose(error,float(r["confidence_halfwidth_mmol_g"]),rel_tol=5e-6,abs_tol=1e-10))
                if r["chemically_admitted"]=="True":
                    admitted.setdefault(r["material_id"],[]).append(r["precision_pass"]=="True")
            triplets=[v for v in admitted.values() if len(v)==3]
            self.assertEqual(len(triplets),summary["admitted_triplets"])
            self.assertEqual(sum(all(v) for v in triplets),summary["precision_qualified_triplets"])

    def test_registered_affinity_studies(self):
        rows=read_table(self.data,"affinity-trajectories.csv.gz")
        self.assertEqual(Counter(r["study"] for r in rows),
                         {"100_family_screen":1204,"targeted_repeat":228,"dispersion_cutoff":24})
        primary=read_table(self.data,"dispersion-contrasts.csv")
        for r in (x for x in primary if x["observable"]=="H2S_over_CO"):
            seeds=[x for x in rows if x["study"]=="dispersion_cutoff"
                   and x["material_id"]==r["material_id"] and x["seed"]==r["seed"]]
            mol={(x["gas"],float(x["effective_host_dispersion_cutoff_A"])):float(x["henry_mol_kg_Pa"]) for x in seeds}
            ratio=mol["H2S",14]*mol["CO",12]/(mol["CO",14]*mol["H2S",12])
            self.assertAlmostEqual(ratio,float(r["ratio_14A_to_12A"]))
            self.assertEqual(r["two_seed_status"],"unresolved")
        contrasts=read_table(self.data,"thermal-contrasts.csv")
        self.assertEqual(len({r["material_id"] for r in contrasts}),100)

    def test_prepared_structure_identity(self):
        with ZipFile(self.data/"raspa-inputs.zip") as z:
            for h,r in self.hosts.items():
                self.assertEqual(sha256(z.read("hosts/"+h+".cif")).hexdigest(),r["prepared_cif_sha256"])
            for model in {r["force_field"] for r in self.rows.values()}:
                self.assertEqual("ff_"+sha256(z.read("models/"+model+".json")).hexdigest()[:12],model)

    def test_preparation_and_status(self):
        self.assertAlmostEqual(inventory("16110N3","CO",30000)["absolute_loading_mmol_g"],0.1526721)
        held=next(h for h,r in self.hosts.items() if r["chemically_admitted"]=="False")
        self.assertEqual(inventory(held,"NO",100000)["status"],"charge_hold")
        self.assertIsNone(inventory(held,"NO",100000)["absolute_loading_mmol_g"])
        with TemporaryDirectory() as tmp:
            dest=Path(tmp)/"run"
            with self.assertRaises(ValueError):prepare(held,"NO",100000,dest)
            prepare("16110N3","CO",30000,dest,seed=89117)
            cfg=json.loads((dest/"simulation.json").read_bytes())
            self.assertEqual((cfg["RandomSeed"],cfg["NumberOfCycles"],cfg["Systems"][0]["ExternalPressure"]),(89117,5000,30000))
            with self.assertRaises(FileExistsError):prepare("16110N3","CO",30000,dest)
        pending=next(k for k,r in self.rows.items() if r["native_status"]!="returned")
        self.assertIsNone(inventory(*pending)["absolute_loading_mmol_g"])

    def test_speciation_and_result_reuse(self):
        with TemporaryDirectory() as tmp:
            path=Path(tmp)/"cache.sqlite"
            get=lambda p:run_skill("speciation",{"pH":p},cache=path)
            first=get(7.05)
            self.assertAlmostEqual(sum(first["result"]["mole_fractions"].values()),1.0)
            self.assertAlmostEqual(first["result"]["mole_fractions"]["H2S_aq"],0.5,places=6)
            self.assertEqual((first["cache"],get(7.05)["cache"],get(8.)["cache"]),("computed","hit","computed"))
            with self.assertRaises(ValueError):get(22.)

    def test_published_reference_and_conditional_solver(self):
        measured=run_skill("release_evidence",{})["result"]
        self.assertEqual(len(measured),8)
        arg=read_reference(self.data,"no-assay-protocol.json");arg.pop("kind")
        result=run_skill("assay_response",arg)["result"]
        fast,slow=result["histories"]
        self.assertLess(fast["product_min"]["griffiths_2003"],slow["product_min"]["griffiths_2003"])
        self.assertGreater(fast["product_min"]["bellamy_2002"],slow["product_min"]["bellamy_2002"])
        for row in (fast,slow): self.assertLess(row["mass_residual_nM"],1e-7)

    def test_phase_exchange_library(self):
        from gasophore.compartment_exchange import simulate
        row=read_table(self.data,"exchange.csv.gz")[0]
        measurement=simulate(row["protocol_json"].encode())
        self.assertAlmostEqual(measurement["final_after_sampling"]["phase_a_umol"],float(row["phase_a_final_umol"]))
        dispatched=run_skill("exchange",{"protocol":json.loads(row["protocol_json"])})["result"]
        self.assertEqual(dispatched["endpoint"],measurement["final_after_sampling"])
        for record in read_table(self.data,"phase-equilibrium.csv.gz")[::173]:
            out=run_skill("phase_balance",{"protocol":json.loads(record["protocol_json"])})["result"]
            self.assertAlmostEqual(out["neutral_free_uM"],float(record["free_uM"]),places=9)
            self.assertLess(abs(out["balance_residual_nmol"]),1e-9)

    def test_registered_chemical_contrast(self):
        result=run_skill("contrast_test",{})["result"]
        self.assertEqual(result["material_id"],"20531N2")
        self.assertTrue(result["supported_on_both"])
        self.assertEqual({r["seed"] for r in result["independent_repeats"]},{7517,8923})
        self.assertAlmostEqual(result["independent_repeats"][0]["difference_mmol_g"],0.0749594)
        self.assertTrue(run_skill("site_contrast",{"material_id":"21823N2"})["result"])

    def test_archive_scores_and_original_numerical_policies(self):
        rows=read_table(self.data,"acquisition-trajectories.csv.gz")
        by_trial={(r["campaign"],r["panel"],int(r["start"]),r["policy"],int(r["acquisition_round"])):r for r in rows}
        history=read_table(self.data,"acquisition-histories.csv.gz")
        for campaign,panel,start in sorted({key[:3] for key in by_trial}):
            for arm in ("astra","sol","numerical","proxy","diversity"):
                for row in replay(campaign,panel,start,arm):
                    expected=by_trial[(campaign,panel,start,arm,row["round"])]
                    self.assertAlmostEqual(row["regret"],float(expected["finite_panel_regret"]))
                    self.assertAlmostEqual(row["top3_recovery"],float(expected["confirmed_top3_recovery"]))
            for pub,arm in [("expected_improvement","numerical"),("geometry","proxy"),("diversity","diversity")]:
                expected=[r["candidate"] for r in history if (r["campaign"],r["panel"],int(r["start"]),r["policy"])==(campaign,panel,start,arm)]
                self.assertEqual(numerical_replay(campaign,panel,start,pub),expected)

    def test_bounded_agent_memory_and_resumption(self):
        def policy(view):
            first=len(view["history"])==0
            return {"hypothesis":"Two source conditions may shift the observed sulfide fraction.",
                    "action":"speciation" if first else "finish","arguments":{"pH":7.05} if first else {},
                    "reason":"Read the calibrated dissolved proportions." if first else "The source fixes the phase basis.",
                    "revision":"Check aqueous pH against the stated reference."}
        with TemporaryDirectory() as tmp:
            path=Path(tmp)/"memory.sqlite"
            a=research("What is the neutral fraction at pH 7.05?",decide=policy,memory=path,max_steps=1)
            b=research("What is the neutral fraction at pH 7.05?",decide=policy,memory=path,max_steps=3)
            self.assertEqual(len(a),1)
            self.assertEqual([s["action"] for s in b],["speciation","finish"])
            self.assertEqual(a[0],b[0])
            with self.assertRaises(ValueError):research("Different question",decide=policy,memory=path)

    def test_models_and_immutable_evidence(self):
        from gasophore.acquisition import expected_improvement
        x={"a":(0.,),"b":(0.5,),"c":(1.,)}
        self.assertEqual(set(expected_improvement(x,{"b":(0.2,0.01)},0.6)),{"a","c"})
        observations=read_table(self.data,"multiobjective-recovery.csv")
        final=[r for r in observations if int(r["materials_queried"])==8]
        for arm,value in [("harness",.8625),("numerical",.8875)]:
            scores=[float(r["frontier_recovery"]) for r in final if r["policy"]==arm]
            self.assertAlmostEqual(sum(scores)/len(scores),value)


if __name__=="__main__":
    unittest.main()
