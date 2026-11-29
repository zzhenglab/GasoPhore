class LoopError(ValueError):
    """An observation, selection, or campaign constraint failed."""


def require(condition,message):
    if not condition:raise LoopError(message)
