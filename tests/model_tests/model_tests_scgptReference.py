"""Opt-in replay on the first 64 frozen barcodes using the upstream encoder on CPU.

Point CDSE_SCGPT_PARITY_CACHE at the cache root containing pca-pilot or scgpt-pilot.
The replay fetches the pinned public sources and checkpoint when absent.
"""

import ast
import __future__
from collections.abc import Mapping
from dataclasses import dataclass
from hashlib import sha256
import os
from pathlib import Path
import re
from subprocess import check_output
import unittest

import numpy as np


REFERENCE = {
    "model/model.py": (
        "4ae77618cc6f12a7d1f6d946fee3f7bd5c56f3e9e103073394a590ceba5a35ed",
        ("TransformerModel", "GeneEncoder", "ContinuousValueEncoder", "MVCDecoder", "Similarity", "ExprDecoder", "ClsDecoder"),
    ),
    "preprocess.py": ("e0928ef5cbbdbe5012869cf890740d972c4faa6852e22006ac8dc52846fd5c84", ("binning", "_digitize")),
    "data_collator.py": ("4543e16e5fd162ba935c8e7687059953503db1878189dfd33c0ecda3375428e9", ("DataCollator",)),
    "utils/util.py": ("3d482631610b5be35474d43b778099e8b515437a0fcde0e3f69d1eef90e05160", ("load_pretrained", "_rename_key")),
}


@unittest.skipUnless(os.environ.get("CDSE_SCGPT_PARITY_CACHE"), "Set CDSE_SCGPT_PARITY_CACHE for upstream parity replay.")
class ScgptReference(unittest.TestCase):
    def test_frozen_cells_against_upstream(self):
        """Cross-check every tensor, token, expression bin and CLS coordinate against upstream."""
        import torch
        from torch import nn
        from cdse_panel.encode_scgpt_cells import encode_scgpt_cells
        from cdse_panel.load_scgpt_encoder import load_scgpt_encoder
        from cdse_panel.prepare_scgpt_inputs import prepare_scgpt_inputs
        from cdse_panel.scgpt_cell_tokens import scgpt_cell_tokens
        from cdse_panel.scgpt_checkpoint_files import SOURCE_REVISION

        cache = Path(os.environ["CDSE_SCGPT_PARITY_CACHE"]).expanduser()
        device = os.environ.get("CDSE_SCGPT_PARITY_DEVICE", "cpu")
        model, vocab, _ = load_scgpt_encoder(cache / "scgpt-human", device)
        repo = Path(__file__).resolve().parents[1]
        frozen = prepare_scgpt_inputs(cache / "GSE133344", repo / "results/rna_pca", cache / "scgpt-pilot")
        barcodes = frozen["cells"].barcode.iloc[:64].tolist()
        counts = frozen["counts"][:64]
        genes = frozen["genes"]
        gene_ids = genes.vocab_id.to_numpy()
        np.testing.assert_array_equal(genes.symbol.map(vocab), gene_ids)

        # Load only the reviewed definitions, bypassing unused training/GPU extension imports.
        namespace = {
            "__name__": __name__, "np": np, "torch": torch, "nn": nn, "Mapping": Mapping,
            "dataclass": dataclass, "re": re, "TransformerEncoder": nn.TransformerEncoder,
            "TransformerEncoderLayer": nn.TransformerEncoderLayer,
        }
        source_dir = cache / "scgpt-pinned-source"
        source_dir.mkdir(parents=True, exist_ok=True)
        for relative, (expected, names) in REFERENCE.items():
            path = source_dir / Path(relative).name
            if not path.exists():
                url = f"https://raw.githubusercontent.com/bowang-lab/scGPT/{SOURCE_REVISION}/scgpt/{relative}"
                content = check_output(["curl", "--fail", "--silent", "--show-error", "--location", "--retry", "2", url])
                self.assertEqual(sha256(content).hexdigest(), expected)
                path.write_bytes(content)
            content = path.read_bytes()
            self.assertEqual(sha256(content).hexdigest(), expected)
            tree = ast.parse(content)
            tree.body = [node for node in tree.body if getattr(node, "name", None) in names]
            self.assertEqual({node.name for node in tree.body}, set(names))
            # String annotations avoid importing optional upstream training dependencies.
            exec(compile(tree, str(path), "exec", __future__.annotations.compiler_flag), namespace)

        upstream = namespace["TransformerModel"](
            ntoken=len(vocab), d_model=512, nhead=8, d_hid=512, nlayers=12, nlayers_cls=3,
            n_cls=1, vocab=vocab, dropout=0.2, pad_token="<pad>", pad_value=-2,
            do_mvc=True, use_fast_transformer=False, pre_norm=False,
        )
        weights = torch.load(cache / "scgpt-human/best_model.pt", weights_only=True, map_location="cpu")
        namespace["load_pretrained"](upstream, weights, verbose=False).eval()
        for name, tensor in model.state_dict().items():
            self.assertTrue(torch.equal(tensor.cpu(), upstream.state_dict()[name]), name)

        collator = namespace["DataCollator"](
            pad_token_id=vocab["<pad>"], pad_value=-2, do_mlm=False, max_length=1200,
            sampling=True, do_binning=True, keep_first_n_tokens=1,
        )
        ref_tokens, ref_values = [], []
        old_numpy_state = np.random.get_state()
        self.addCleanup(np.random.set_state, old_numpy_state)
        with torch.random.fork_rng(devices=[]):
            for row, barcode in enumerate(barcodes):
                values = counts[row].toarray()[0]
                ids = np.flatnonzero(values)
                digest = sha256(f"4486\0{barcode}".encode()).digest()
                np.random.seed(int.from_bytes(digest[:4], "little"))
                torch.random.default_generator.manual_seed(int.from_bytes(digest[4:12], "little"))
                batch = collator([{
                    "genes": torch.from_numpy(np.insert(gene_ids[ids], 0, vocab["<cls>"])),
                    "expressions": torch.from_numpy(np.insert(values[ids].astype(np.float32), 0, -2.0)),
                }])
                tokens, binned = scgpt_cell_tokens(gene_ids[ids], values[ids], vocab["<cls>"], barcode, 4486)
                np.testing.assert_array_equal(tokens, batch["gene"][0].numpy())
                np.testing.assert_array_equal(binned, batch["expr"][0].numpy())
                ref_tokens.append(batch["gene"][0])
                ref_values.append(batch["expr"][0])

        previous_threads = torch.get_num_threads()
        self.addCleanup(torch.set_num_threads, previous_threads)
        torch.set_num_threads(min(previous_threads, 4))
        reference = []
        with torch.inference_mode():
            for start in range(0, len(barcodes), 8):
                ids = nn.utils.rnn.pad_sequence(ref_tokens[start:start + 8], batch_first=True, padding_value=vocab["<pad>"])
                values = nn.utils.rnn.pad_sequence(ref_values[start:start + 8], batch_first=True, padding_value=-2.0)
                vector = upstream._encode(ids, values, src_key_padding_mask=ids.eq(vocab["<pad>"]))[:, 0, :].numpy()
                reference.append(vector / np.linalg.norm(vector, axis=1, keepdims=True))
        actual = encode_scgpt_cells(model, vocab, counts, genes.symbol, barcodes)
        np.testing.assert_allclose(actual, np.concatenate(reference), rtol=2e-4, atol=1e-5)
