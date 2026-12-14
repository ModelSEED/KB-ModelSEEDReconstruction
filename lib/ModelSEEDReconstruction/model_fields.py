"""Descriptive fields of a reconstructed KBaseFBA.FBAModel."""

MODEL_SOURCE = "ModelSEED"
MODEL_TYPE = "GenomeScale"


def set_reconstruction_fields(model, model_id):
    """Fill the FBAModel's source, source_id and type.

    A cobrakbase FBAModel created from just an id and a name leaves all three
    empty, so every reconstructed model was saved with source "", source_id ""
    and type "", and the Narrative's model viewer showed Source and Model type
    blank. Values already set (e.g. on an imported model) are kept.
    """
    if not model.source:
        model.source = MODEL_SOURCE
    if not model.source_id:
        model.source_id = model_id
    if not model.model_type:
        model.model_type = MODEL_TYPE
    return model
