#!/bin/bash
# Prints the batch template (`./mfc.sh run -c <template>`) a CI cluster lane runs with.
# Lane names stay fixed so benchmark history keeps its keys; the templates are named after the compiler:
# frontier.mako is AMD flang (the default) and frontier_cce.mako is Cray CCE.
case "$1" in
    frontier)     echo frontier_cce ;;
    frontier_amd) echo frontier ;;
    *)            echo "$1" ;;
esac
