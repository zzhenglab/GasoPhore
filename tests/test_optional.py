"""Numerical checks for optional molecular, crystal and model-client adapters."""
from importlib.util import find_spec
import json
from pathlib import Path
import unittest
from unittest.mock import patch
from zipfile import ZipFile

from gasophore.dataset import data_directory


class OptionalTests(unittest.TestCase):
    @unittest.skipUnless(find_spec("rdkit"),"Install the chemistry extra")
    def test_molecular_graph_and_isotope(self):
        from gasophore.linker_chemistry import profile
        from gasophore.isotope_accounting import atom_inventory
        r=profile("O=C(O)c1ccc(C(=O)O)cc1")
        self.assertEqual(r["formula"],"C8H6O4")
        self.assertEqual(r["functional_group_counts"]["carboxylic_acid"],2)
        self.assertGreater(r["molar_mass_g_mol"],166)
        self.assertNotEqual(atom_inventory("[13C-]#[O+]"),atom_inventory("[C-]#[O+]"))

    @unittest.skipUnless(find_spec("gemmi"),"Install the geometry extra")
    def test_periodic_crystal(self):
        from gasophore.pore_wall import read_sites
        import numpy as np
        with ZipFile(data_directory()/"raspa-inputs.zip") as z:
            symbols,fractional,basis=read_sites(z.read("hosts/05000N2.cif"))
        self.assertEqual(len(symbols),84)
        self.assertEqual(len(fractional),84)
        self.assertAlmostEqual(abs(np.linalg.det(basis)),1231.597665,places=4)

    @unittest.skipUnless(find_spec("sklearn"),"Install the chemistry extra")
    def test_source_separated_feature_learning(self):
        from gasophore.screen_learning import BLOCKS,summarize_screen
        from gasophore.dataset import indices
        hosts,states=indices(data_directory())
        cols={"pld":"PLD_A","lcd":"LCD_A","pv":"pore_volume_cm3_g","density":"density_g_cm3","probeArea":"probe_surface_area_m2_g",
              "charge":"mean_absolute_charge_e","wallN15":"wall_N_percent_probe_1p5_A","wallO15":"wall_O_percent_probe_1p5_A"}
        rows=[]
        sources=set()
        for h,host in sorted(hosts.items()):
            row=states.get((h,"CO",30000,298.))
            if not row or row["precision_pass"]!="True" or row["chemically_admitted"]!="True" or host["source_doi"] in sources:
                continue
            sources.add(host["source_doi"])
            rows.append({"crystal":h,"group":host["source_doi"],"q":float(row["absolute_loading_mmol_g"]),
                         "x":{k:float(host[c]) if host[c] else None for k,c in cols.items()}})
            if len(rows)==45:break
        result=summarize_screen(json.dumps({"scope":"admitted_research","condition":"CO at 0.30 bar, single preparation per source",
                                             "unit":"mmol/g","rows":rows}).encode())
        self.assertEqual(result["structures"],45)
        self.assertEqual(result["independent_groups"],45)
        self.assertEqual(set(result["block_permutation"]),set(BLOCKS))

    @unittest.skipUnless(find_spec("openai"),"Install the agent extra")
    def test_openai_adapter_without_provider_call(self):
        from gasophore.agent import openai_policy
        from types import SimpleNamespace
        answer={"hypothesis":"Speciation is set by the bulk pH.","action":"speciation","arguments_json":'{"pH":7.4}',
                "reason":"Calculate the neutral fraction.","revision":"Test the declared medium."}
        with patch("openai.OpenAI") as sdk:
            sdk.return_value.responses.create.return_value=SimpleNamespace(output_text=json.dumps(answer))
            choice=openai_policy("test-model")({"history":[],"skills":{"speciation":{}}})
            request=sdk.return_value.responses.create.call_args.kwargs
        self.assertTrue(request["text"]["format"]["strict"])
        self.assertFalse(request["store"])
        self.assertEqual(choice["arguments"],{"pH":7.4})
