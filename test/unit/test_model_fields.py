"""Unit test (no KBase services) for the reconstructed model's source/type fields.

    pip install pytest git+https://github.com/cshenry/cobrakbase.git@525409070d11fc1efd8fe5daf9069fd519d563c2
    PYTHONPATH=lib pytest test/unit
"""
from cobrakbase.core.kbasefba import FBAModel

from ModelSEEDReconstruction.model_fields import MODEL_SOURCE, MODEL_TYPE, set_reconstruction_fields


def _built_like_the_app():
    # exactly how build_metabolic_models creates the model
    return FBAModel({"id": "Ecoli.mdl", "name": "Escherichia coli"})


def test_model_built_like_the_app_has_empty_fields_without_the_fix():
    m = _built_like_the_app()
    assert (m.source, m.source_id, m.model_type) == ("", "", "")


def test_fields_are_filled_and_saved_in_the_workspace_object():
    m = set_reconstruction_fields(_built_like_the_app(), "Ecoli.mdl")
    assert (m.source, m.source_id, m.model_type) == (MODEL_SOURCE, "Ecoli.mdl", MODEL_TYPE)
    # the same properties FBAModel.get_data() writes as data["source"/"source_id"/"type"]
    assert m.notes[FBAModel.SBML_FIELD_SOURCE] == MODEL_SOURCE
    assert m.notes[FBAModel.SBML_FIELD_MODEL_TYPE] == MODEL_TYPE


def test_values_already_set_are_kept():
    m = _built_like_the_app()
    m.source, m.source_id, m.model_type = "KBase Central Store", "iJO1366", "Curated"
    set_reconstruction_fields(m, "Ecoli.mdl")
    assert (m.source, m.source_id, m.model_type) == ("KBase Central Store", "iJO1366", "Curated")
