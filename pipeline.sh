#!/bin/bash

run_in_docker_qiime() {
  docker run -v $PWD:/data --rm quay.io/qiime2/amplicon:2025.7 /bin/bash -c "$1"
}
run_in_docker_qiime "./pipeline_qiime.sh"
