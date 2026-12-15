#!/usr/bin/env bash

set -o errexit -o nounset -o pipefail
export CROMWELL_BUILD_REQUIRES_SECURE=true
# import in shellcheck / CI / IntelliJ compatible ways
# shellcheck source=/dev/null
source "${BASH_SOURCE%/*}/test.inc.sh" || source test.inc.sh

cromwell::build::setup_common_environment

cromwell::build::setup_centaur_environment

cromwell::build::assemble_jars

export AWS_SHARED_CREDENTIALS_FILE="${CROMWELL_BUILD_RESOURCES_DIRECTORY}"/aws_credentials
export AWS_CONFIG_FILE="${CROMWELL_BUILD_RESOURCES_DIRECTORY}"/aws_config

if [[ ! -f "${AWS_SHARED_CREDENTIALS_FILE}" ]]; then
    echo "AWS credentials are not available: the AWS key has not been moved to Google Secret Manager yet (CTM-846)." >&2
    exit 1
fi

cromwell::build::run_centaur \
    -p 100 \
    -i awsbatch_labels \

cromwell::build::generate_code_coverage

cromwell::build::print_workflow_statistics
