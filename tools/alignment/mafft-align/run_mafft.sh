#!/bin/sh
# POSIX wrapper mapping LocalBiolab strategy presets to documented MAFFT v7.525 flags.
set -eu

THREADS=1
STRATEGY="--auto"
MAXITER=1000
INPUT=""

for arg in "$@"; do
    case "$arg" in
        --threads=*) THREADS="${arg#--threads=}" ;;
        --strategy=*) STRATEGY="${arg#--strategy=}" ;;
        --maxiterate=*) MAXITER="${arg#--maxiterate=}" ;;
        --in=*) INPUT="${arg#--in=}" ;;
    esac
done

case "$STRATEGY" in
    --auto|auto)
        exec mafft --thread "$THREADS" --auto "$INPUT"
        ;;
    --fft|fft|fftns2|--fftns)
        exec mafft --thread "$THREADS" --retree 2 --maxiterate 0 "$INPUT"
        ;;
    --localpair|localpair|linsi)
        exec mafft --thread "$THREADS" --maxiterate "$MAXITER" --localpair "$INPUT"
        ;;
    --globalpair|globalpair|ginsi)
        exec mafft --thread "$THREADS" --maxiterate "$MAXITER" --globalpair "$INPUT"
        ;;
    --genafpair|genafpair|einsi)
        exec mafft --thread "$THREADS" --maxiterate "$MAXITER" --genafpair "$INPUT"
        ;;
    *)
        exec mafft --thread "$THREADS" "$STRATEGY" "$INPUT"
        ;;
esac
