"""Regression for uniquely named Pages artifacts on workflow retries."""
import pathlib
import re
import unittest

class PagesArtifactTests(unittest.TestCase):
    def test_upload_and_deploy_use_same_attempt_specific_artifact(self):
        workflow = (pathlib.Path(__file__).resolve().parents[1] /
                    ".github/workflows/pages.yml").read_text()
        upload = re.search(r"uses: actions/upload-pages-artifact@[^\n]+\n"
                           r"(?P<config>(?: {10}[^\n]*\n| {8}with:\n)+)", workflow)
        deploy = re.search(r"uses: actions/deploy-pages@[^\n]+\n"
                           r"(?P<config>(?: {10}[^\n]*\n| {8}with:\n)+)", workflow)
        self.assertIsNotNone(upload)
        self.assertIsNotNone(deploy)
        expected = "github-pages-${{ github.run_attempt }}"
        for match, key in ((upload, "name"), (deploy, "artifact_name")):
            values = re.findall(r"^ {10}" + key + r": (.+)$",
                                match.group("config"), re.M)
            self.assertEqual(values, [expected])
