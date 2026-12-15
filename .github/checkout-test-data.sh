#!/usr/bin/env bash
# The 0.11.0 checker reads adjacent sidecars in the archived problem-first layout.
set -euo pipefail

root=${1:?usage: checkout-test-data.sh DESTINATION [full|smoke]}
mode=${2:-full}
archive=c2c70851d28d6a9d0bc2b1d5e0f53d6e05abceac
org=https://github.com/ANR-MAMUT

checkout_tree() {
    local directory=$1 repo=$2 revision=$3
    shift 3
    git init -q "$directory"
    git -C "$directory" remote add origin "$org/$repo.git"
    git -C "$directory" fetch -q --depth=1 --filter=blob:none origin "$revision"
    git -C "$directory" sparse-checkout set --cone "$@"
    git -C "$directory" checkout -q --detach "$revision"
    test "$(git -C "$directory" rev-parse HEAD)" = "$revision"
}

checkout_family() {
    local problem=$1 family=$2
    local path="benchmarks/$problem/$family"
    local kind type pin name
    shift 2
    read -r kind type pin name < <(git -C "$root" ls-tree "$archive" -- "$path")
    if [[ $kind != 160000 || $type != commit || $name != "$path" ]]; then
        echo "Expected a gitlink at $path in $archive" >&2
        exit 1
    fi
    echo "$path at $pin"
    checkout_tree "$root/$path" "MAMUT-routing-$problem-$family" "$pin" "$@"
}

if [[ $mode == smoke ]]; then
    checkout_tree "$root" MAMUT-routing-archive-2026-11 "$archive" benchmarks/TDVRPTW/Dabia2013/n=25
    checkout_family TDVRPTW Rifki2020 n=10
elif [[ $mode == full ]]; then
    checkout_tree "$root" MAMUT-routing-archive-2026-11 "$archive" benchmarks/{TDVRP,TDVRPTW}/Dabia2013
    for problem in TDVRP TDVRPTW; do
        checkout_family "$problem" Rifki2020 n={10,20,30,40,50}
        checkout_family "$problem" Ari2018 n={15,40}
    done
    checkout_family TDVRP Vu2020 n=59
    checkout_family TDVRPTW Vu2020 n={59,99}
    checkout_family TDVRPTW Blauth2024 n=10
else
    echo "Unknown test data selection: $mode" >&2
    exit 2
fi
