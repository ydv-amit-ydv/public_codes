"""A model that fails must not throw away the models that worked.

try_model() runs one model; if it raises (the tool is broken, hung or returned nothing) the failure is written to the log, the stage is closed with the
reason, a warning is added to the run, and the pipeline goes on without that model. If every selected model fails, the run fails as before.

It is also where a model's finished output is kept, because it is the one point every
model in every arm passes through. Give it `memo`, a fingerprint of the inputs from
common.runstore, and the result is stored when the model succeeds and handed straight back
on a later run that asks the same question. That is what makes a run which lost one model
cheap to repeat: the twelve that worked are read back in a moment, and only the one that
failed actually runs again. Pressing Run a second time is how a partial result is
upgraded, and a run you cancelled keeps whatever had already finished.

No memo, no storing: an arm that has not been given one behaves exactly as before.
"""
from common import runstore
from common.jobs import Cancelled, ToolHung


def try_model(name, stage, fn, job, warns, failed, memo=None):
    """-> fn()'s result, or None when it failed (then `name` is appended to `failed`).

    `memo` is a fingerprint from runstore.fingerprint(), or None. Note that a *failure* is
    never stored: a tool that was broken on Tuesday and fixed on Wednesday has to be given
    the chance to run again, so only a result is remembered.
    """
    if memo:
        hit = runstore.get(memo)
        if hit is not None:
            result, extra = hit
            job.log(f"\u21bb {name}: reusing the result an earlier run already produced")
            job.finish_stage(stage, "reused from an earlier run")
            return (result, extra) if extra is not None else result
    try:
        out = fn()
    except Cancelled:
        raise
    except (Exception, ToolHung) as e:                       # noqa: BLE001 - reported to the user, never silently dropped
        msg = f"{type(e).__name__}: {e}"
        job.log(f"\u2717 {name} failed and is skipped: {msg[:400]}")
        job.finish_stage(stage, f"FAILED, skipped: {str(e)[:120]}")
        warns.append(f"{name} failed and was left out of this run ({str(e)[:300]}). The other models were not affected.")
        failed.append(name)
        return None
    if memo and out is not None:
        # Several callers return (frame, warnings); store the two halves as they came so
        # the warnings a reused model produced are not silently dropped the second time.
        if isinstance(out, tuple) and len(out) == 2:
            runstore.put(memo, out[0], out[1])
        else:
            runstore.put(memo, out)
    return out
