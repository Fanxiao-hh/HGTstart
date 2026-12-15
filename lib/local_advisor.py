"""Opt-in local intent classifier for the resource planner. It cannot launch jobs."""
import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys

WEIGHTS = 'Qwen3-0.6B-Q8_0.gguf'
DIGEST = '9465e63a22add5354d9bb4b99e90117043c7124007664907259bd16d043bb031'
SIZE = 639446688
LABELS = ('balanced', 'memory', 'storage', 'throughput', 'threads')
DESCRIPTION = {
    'memory': 'Limit simultaneous jobs. Set --memory-gib and --job-gib using measured RAM.',
    'storage': 'Consider --lean-scratch for a new MMseqs run. Cache rebuilding can take longer.',
    'throughput': 'Favor independent jobs only when memory and I/O allow.',
    'threads': 'Favor a single job with more threads for a large task.',
    'balanced': 'Use the balanced layout and measure a pilot case before scaling up.',
}


def resolve_model(path):
    target = Path(path).expanduser()
    if target.is_dir():
        target = target/'models'/'Qwen3-0.6B'/WEIGHTS
    if not target.is_file() or target.stat().st_size != SIZE:
        raise ValueError('missing or incomplete Qwen3-0.6B Q8_0 model')
    sig = hashlib.sha256()
    with target.open('rb') as f:
        for block in iter(lambda: f.read(2**20), b''):
            sig.update(block)
    if sig.hexdigest() != DIGEST:
        raise ValueError('unexpected model checksum')
    return target.resolve()


def runtime():
    system = 'mac' if sys.platform == 'darwin' else 'linux'
    bundled = Path(__file__).resolve().parents[1]/'vendor'/system/'llama'/'llama-cli'
    if not bundled.is_file() or not os.access(bundled, os.X_OK):
        raise ValueError('llama-cli is not installed')
    return str(bundled)


def classify(path, goal, cpus):
    if not goal.strip() or len(goal.encode()) > 512 or '<|' in goal or '\x00' in goal:
        raise ValueError('provide a short resource preference')
    engine = runtime()
    model = resolve_model(path)
    prompt = ('Classify resource preferences. Options: memory, storage, throughput, threads, balanced.\n'
              'Request: Low RAM\nClass: memory\nRequest: Single heavy task\nClass: threads\n'
              'Request: Save disk space\nClass: storage\nRequest: Many short parallel jobs\nClass: throughput\n'
              'Request: Unknown or mixed\nClass: balanced\nRequest: Keep memory use low\nClass: memory\n'
              'Request: Avoid disk quota limits\nClass: storage\nRequest: Independent small tasks\nClass: throughput\n'
              'Request: Focus all threads on one complex job\nClass: threads\n'
              'Request: No preference\nClass: balanced\nRequest: ' + ' '.join(goal.split()) + '\nClass:')
    grammar = 'root ::= " " (' + ' | '.join('"%s"' % label for label in LABELS) + ')'
    cmd = [engine, '-m', str(model), '-t', str(min(cpus, 2)), '--device', 'none',
           '-ngl', '0', '-c', '1024', '-n', '8', '--temp', '0', '--no-display-prompt',
           '--no-conversation', '--no-warmup', '--simple-io', '--grammar', grammar, '-p', prompt]
    env = {k:v for k,v in os.environ.items() if not k.startswith(('LLAMA_ARG_', 'HF_'))}
    env.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
    proc = subprocess.run(cmd, text=True, stdin=subprocess.DEVNULL, capture_output=True,
                          timeout=45, check=True, env=env)
    answer = re.sub(r'\s*\[end of text\]\s*$', '', proc.stdout).strip()
    if answer not in LABELS:
        raise ValueError('unrecognized model output')
    if goal.lower().strip() in ('balanced', 'no preference', 'default', 'auto'):
        return 'balanced'
    return answer


def recommend(path, goal, cpus, choices):
    """Return a validated candidate. Resource limits are always determined by plans()."""
    try:
        label = classify(path, goal, cpus)
    except (ValueError, OSError, subprocess.SubprocessError) as exc:
        reason = str(exc) if isinstance(exc, ValueError) else type(exc).__name__
        print('Advisor unavailable (%s). Using rule-based recommendations.' % reason, file=sys.stderr)
        return choices[0], 'balanced', 'rules'
    chosen = choices[0]
    if label in ('memory','threads'):
        chosen = min(choices, key=lambda r:r['pj'])
    elif label == 'throughput':
        chosen = max(choices, key=lambda r:r['pj'])
    return chosen, label, 'Qwen3-0.6B / CPU'
