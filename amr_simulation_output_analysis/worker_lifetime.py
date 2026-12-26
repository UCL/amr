"""Shared startup and cancellation handling for isolated Linux report workers."""

import ctypes
import os
import signal
import sys
import time


# These workloads can overlap during the default CLI report. Keep the
# reservations in one place so new renderers cannot reuse occupied CPUs.
MAX_REGIONAL_CPUS = 6
MAX_DETAIL_WORKERS = 4


def watch_parent(parent):
    # Linux delivers SIGKILL even inside a native tokenizer or a rendering call.
    # Recheck the parent PID to catch a death before prctl took effect.
    pr_set_pdeathsig = 1
    if ctypes.CDLL(None, use_errno=True).prctl(pr_set_pdeathsig, signal.SIGKILL, 0, 0, 0):
        raise OSError(ctypes.get_errno(), "Cannot watch report worker parent")
    if os.getppid() != parent:
        raise SystemExit(1)
    # A background job can inherit an ignored SIGINT. Its workers share the
    # process group, so resetting them would let Ctrl-C abort the report.
    if signal.getsignal(signal.SIGINT) != signal.SIG_IGN:
        signal.signal(signal.SIGINT, signal.SIG_DFL)


def worker_environment():
    """Prevent nested library pools from spending the CPU allowance twice."""
    return dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
                OMP_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1", BLIS_NUM_THREADS="1",
                POLARS_MAX_THREADS="1")


def check_cancelled(status):
    if status == -signal.SIGINT:
        raise KeyboardInterrupt
    if status == -signal.SIGTERM:
        raise SystemExit(128 + signal.SIGTERM)


def reap(child):
    status = child.poll()
    if status is None:
        child.kill()
    final_status = child.wait()
    # A sibling can have been cancelled while another worker was failing
    # or starting. Never convert that cancellation into a serial retry.
    if not isinstance(sys.exc_info()[1], (KeyboardInterrupt, SystemExit)):
        check_cancelled(final_status if status is None else status)


def wait_for_workers(pending, kind, *, timeout, progress=None):
    """Wait at most timeout seconds per worker without observable progress.

    An optional cumulative counter renews only that child's deadline. Each
    caller owns cleanup on exit, including cancellation and partial startup.
    """
    deadlines = dict.fromkeys(pending, time.monotonic() + timeout)
    observed = {}
    while pending:
        now = time.monotonic()
        for child in pending.copy():
            status = child.poll()
            if status is not None:
                check_cancelled(status)
                if status:
                    raise ValueError(f"{kind} worker exited with status {status}")
                pending.remove(child)
                continue
            if progress is not None:
                count = progress(child)
                if count > observed.get(child, 0):
                    observed[child] = count
                    deadlines[child] = now + timeout
            if now >= deadlines[child]:
                raise TimeoutError(f"Timed out waiting for {kind} workers")
        if pending:
            time.sleep(0.02)
