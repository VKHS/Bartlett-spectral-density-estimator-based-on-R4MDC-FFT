"""The small vector set that ships with the RTL bench must be what the golden model produces today."""

from pathlib import Path

from bartlett_r4mdc import R4MDCConfig
from bartlett_r4mdc.twiddle import write_rom_mem
from bartlett_r4mdc.vectors import write_vector_set

SHIPPED = Path(__file__).resolve().parents[2] / "rtl" / "tb" / "vectors_n16"


def test_shipped_vectors_are_current(tmp_path):
    write_vector_set(tmp_path, R4MDCConfig(log4n=2, w=16, t=16))
    for name in ("in.mem", "exp_fft.mem", "exp_psd.mem", "exp_bin.mem"):
        assert (tmp_path / name).read_text() == (SHIPPED / name).read_text(), name
    write_rom_mem(tmp_path / "twiddle.mem", 16, 16)
    assert (tmp_path / "twiddle.mem").read_text() == (SHIPPED / "twiddle.mem").read_text()
