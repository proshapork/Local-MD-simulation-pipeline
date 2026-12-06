import json
import unittest

from local_md_pipeline.core import add_system, create_project, create_run, validate_project


class ProjectModelTest(unittest.TestCase):
    def test_project_input_checksums_and_run_isolation(self):
        import tempfile
        with tempfile.TemporaryDirectory() as temporary:
            tmp_path = __import__("pathlib").Path(temporary)
            source = tmp_path / "protein.pdb"
            source.write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n")
            project = create_project(tmp_path / "project")
            add_system(project, "one", source)
            self.assertEqual(validate_project(project, "one"), [])
            run1 = create_run(project, "one", run_id="run-a")
            run2 = create_run(project, "one", run_id="run-b")
            self.assertNotEqual(run1, run2)
            self.assertEqual(json.loads((run1 / "run.json").read_text())["status"], "created")
            (project / "inputs/proteins/one_protein.pdb").write_text("changed")
            self.assertTrue(any("checksum changed" in message for message in validate_project(project, "one")))
