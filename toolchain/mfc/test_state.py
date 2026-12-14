import dataclasses
import itertools

from .state import MFCConfig, gpuConfigOptions


def _old_make_slug(cfg: MFCConfig) -> str:
    """Verbatim pre-refactor implementation; slugs name build directories, so output must not change."""
    options = []
    for k, v in sorted(cfg.items(), key=lambda x: x[0]):
        cli_k = k.replace("_", "-")
        if k == "gpu":
            options.append(f"--{v}-{cli_k}")
        else:
            options.append(f"--{'no-' if not v else ''}{cli_k}")
    return "_".join(options)


def test_make_slug_is_byte_identical_to_previous_implementation():
    bool_fields = [f.name for f in dataclasses.fields(MFCConfig) if f.name != "gpu"]
    gpus = [e.value for e in gpuConfigOptions]
    cfgs = [MFCConfig()]
    for gpu, flip in itertools.product(gpus, bool_fields):
        cfg = MFCConfig()
        cfg.gpu = gpu
        setattr(cfg, flip, not getattr(cfg, flip))
        cfgs.append(cfg)
    for cfg in cfgs:
        assert cfg.make_slug() == _old_make_slug(cfg)
