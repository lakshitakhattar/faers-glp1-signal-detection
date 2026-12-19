import importlib.util
from pathlib import Path

spec = importlib.util.spec_from_file_location(
    "tri", Path(__file__).resolve().parents[1] / "scripts" / "17_triangulate.py")
tri = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tri)


def test_label_hit_finds_adverse_reaction_with_us_spelling():
    text = {"adverse_reactions": "Neurologic: dysesthesia, headache. Skin: alopecia."}
    assert tri.label_hit(text, "Dysaesthesia")[0]
    assert tri.label_hit(text, "Alopecia")[1] == "adverse_reactions"


def test_label_hit_ignores_precaution_wording():
    text = {"warnings_and_cautions": "Not recommended in patients with severe gastroparesis. "
                                     "The drug delays gastric emptying."}
    assert not tri.label_hit(text, "Gastroparesis")[0]
    assert not tri.label_hit(text, "Impaired gastric emptying")[0]


def test_label_hit_whole_word_only():
    text = {"adverse_reactions": "hypoglycemia was reported"}
    assert not tri.label_hit(text, "Glycaemia")[0]
    assert tri.label_hit(text, "Hypoglycaemia")[0]
