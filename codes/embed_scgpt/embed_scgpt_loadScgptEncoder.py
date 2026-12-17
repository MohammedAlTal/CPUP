from collections import OrderedDict
import json

import torch
from torch import nn

from .scgpt_checkpoint_files import (
    CHECKPOINT_REVISION, CHECKPOINT_SHA256, SOURCE_REVISION, scgpt_checkpoint_files,
)


def load_scgpt_encoder(checkpoint_dir, device="cpu"):
    """Load and compare every frozen encoder tensor to the verified whole-human checkpoint."""
    directory = scgpt_checkpoint_files(checkpoint_dir)
    config = json.loads((directory / "args.json").read_text())
    vocab = json.loads((directory / "vocab.json").read_text())
    width = config["embsize"]
    dropout = config["dropout"]
    model = nn.Module()
    model.encoder = nn.Sequential(OrderedDict([
        ("embedding", nn.Embedding(len(vocab), width, padding_idx=vocab[config["pad_token"]])),
        ("enc_norm", nn.LayerNorm(width)),
    ]))
    model.value_encoder = nn.Sequential(OrderedDict([
        ("linear1", nn.Linear(1, width)), ("activation", nn.ReLU()),
        ("linear2", nn.Linear(width, width)), ("norm", nn.LayerNorm(width)),
        ("dropout", nn.Dropout(dropout)),
    ]))
    layer = nn.TransformerEncoderLayer(
        width, config["nheads"], config["d_hid"], dropout, batch_first=True,
    )
    model.transformer_encoder = nn.TransformerEncoder(
        layer, config["nlayers"], enable_nested_tensor=False,
    )
    state = torch.load(directory / "best_model.pt", weights_only=True, map_location="cpu")
    encoder_weights = {}
    remapped = 0
    for name, tensor in state.items():
        if name.startswith(("encoder.", "value_encoder.", "transformer_encoder.")):
            standard_name = name.replace(".self_attn.Wqkv.", ".self_attn.in_proj_")
            encoder_weights[standard_name] = tensor
            remapped += int(name != standard_name)
    model.load_state_dict(encoder_weights, strict=True)
    for name, tensor in model.state_dict().items():
        if not torch.equal(tensor, encoder_weights[name]):
            raise ValueError(f"Frozen scGPT tensor differs after loading: {name}")
    if len(encoder_weights) != 153 or remapped != 24:
        raise ValueError("Unexpected encoder tensor inventory in the whole-human checkpoint")
    audit = {
        "checkpoint": "wanglab/scGPT-human", "checkpoint_revision": CHECKPOINT_REVISION,
        "source_revision": SOURCE_REVISION, "sha256": dict(CHECKPOINT_SHA256),
        "verified_encoder_tensors": len(encoder_weights), "remapped_qkv_tensors": remapped,
        "precision": "float32", "device": str(torch.device(device)),
        "torch_version": str(torch.__version__),
    }
    return model.eval().requires_grad_(False).to(device), vocab, audit
