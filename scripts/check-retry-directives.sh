#!/usr/bin/env bash
# Check that every process in modules/ declares the shared retry directives from modules/retry.nf.
# The config files declare no errorStrategy or maxRetries, so a process without them would not
# retry at all, not even after a preemption.
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")/.."

# Each pattern must match one line per process. errorStrategy's call may be on the next line.
required=(
    '^ +memory \{ oomMemoryOf\(task, '
    '^ +time \{ retryTimeOf\(task, '
    '^ +errorStrategy \{'
    'retryErrorStrategy\(task, '
    '^ +maxRetries \{ retryMaxRetries\(\) \}'
)

failed=0
for module in modules/*.nf; do
    num_processes=$(grep -c -E '^process [A-Z_0-9]+ \{' "$module" || true)
    if [ "$num_processes" -eq 0 ]; then
        continue
    fi
    for pattern in "${required[@]}"; do
        num_found=$(grep -c -E "$pattern" "$module" || true)
        if [ "$num_found" -ne "$num_processes" ]; then
            1>&2 echo "$module: $num_processes process(es) but $num_found match(es) of /${pattern}/"
            failed=1
        fi
    done
done

if [ "$failed" -ne 0 ]; then
    1>&2 echo "Every process must declare memory, time, errorStrategy and maxRetries using modules/retry.nf"
    exit 1
fi
