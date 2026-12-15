from pathlib import Path
import pytest
pytest.importorskip("streamlit")
from streamlit.testing.v1 import AppTest
def test_ui():
    a=AppTest.from_file(Path(__file__).resolve().parents[1]/"research_ui.py",default_timeout=30).run()
    assert not a.exception
    a.slider[0].set_value(-.9).run()
    assert not a.exception
