#!/bin/bash
# Prints the batch template (`./mfc.sh run -c <template>`) a CI cluster lane runs with, for the checkout in the
# current directory. Lane names stay fixed so benchmark history keeps its keys; templates are named after the
# compiler (frontier.mako = AMD flang, frontier_cce.mako = Cray CCE). Older checkouts, such as the master tree a
# PR's bench job also submits from, still have frontier.mako = Cray CCE and frontier_amd.mako = AMD flang.
case "$1" in
    frontier)     candidates="frontier_cce frontier" ;;
    frontier_amd) candidates="frontier_amd frontier" ;;
    *)            candidates="$1" ;;
esac
for t in $candidates; do
    [ -f "toolchain/templates/$t.mako" ] && break
done
echo "$t"
