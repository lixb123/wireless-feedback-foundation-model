# Public data schema

features/*.npy stores one 80-dimensional derived feature row per record. Rows align with the corresponding sanitized JSON file by row. The arrays contain decoder and report features used by the scoring model. Raw IQ recordings are not included.

The JSON metadata retains channel, nominal power setting, noise scale, run/cohort split, first-pass status, CRC, requested mask, repair label, and reply label. It omits MAC addresses, serial numbers, local file paths, aligned hashes, and sequence identifiers.

results/*.csv contains anonymized group-level audit results. timely=1 means the recovered message was confirmed within the 40-ms experiment deadline under the recorded accounting rule.
