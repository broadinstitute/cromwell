#!/usr/bin/env bash
#
# Renders the secret CI resources into the given directory from Google Secret Manager in broad-dsde-cromwell-dev.
# Replaces the Vault/consul-template rendering of src/ci/resources/*.ctmpl (CTM-846).
#
# In GitHub Actions, CROMWELL_CI_GSM_ACCESS_TOKEN holds a token for cromwell-ci-secrets@ obtained through Workload
# Identity Federation. Locally, the token comes from your gcloud login, which needs read access to the secrets below.
#
# Not rendered: aws_credentials (the AWS key is not in GSM yet, so the AWS suites fail), and the templates for the
# perf SA, TESK and FTP, which no suite uses.

set -euo pipefail

out_dir="${1:?usage: render_ci_secrets.sh <output directory>}"
src_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../resources" && pwd)"
project="broad-dsde-cromwell-dev"
dockerhub_kms_key_name="projects/broad-dsde-cromwell-dev/locations/global/keyRings/tj-test-private-dockerhub/cryptoKeys/tj-test-papi2"
# Name of the Cromwell auth, defined in gcp_batch_application.inc.conf, used to encrypt the Docker Hub token with KMS.
dockerhub_kms_auth="service_account"

if [[ -n "${CROMWELL_CI_GSM_ACCESS_TOKEN:-}" ]]; then
    access_token="${CROMWELL_CI_GSM_ACCESS_TOKEN}"
else
    access_token="$(gcloud auth print-access-token)"
fi

mask() {
    if [[ "${GITHUB_ACTIONS:-}" == "true" ]]; then
        echo "::add-mask::$1"
    fi
}

read_secret() {
    local secret_name="$1"
    curl --silent --show-error --fail \
        --header "Authorization: Bearer ${access_token}" \
        "https://secretmanager.googleapis.com/v1/projects/${project}/secrets/${secret_name}/versions/latest:access" \
    | jq --raw-output --exit-status '.payload.data' \
    | base64 --decode
}

base64_one_line() {
    base64 | tr -d '\n'
}

write_file() {
    local path="${out_dir}/$1"
    cat > "${path}"
    echo "Rendered ${path}"
}

mkdir -p "${out_dir}"

cromwell_sa="$(read_secret ci-cromwell-sa-json)"
centaur_sa="$(read_secret ci-centaur-sa-json)"
requester_pays_sa="$(read_secret ci-centaur-requester-pays-sa-json)"
google_compute_sa="$(read_secret ci-centaur-google-compute-sa-json)"
docker_username="$(read_secret private_docker_username)"
docker_password="$(read_secret private_docker_password)"
mask "${docker_password}"

docker_token="$(printf '%s:%s' "${docker_username}" "${docker_password}" | base64_one_line)"
mask "${docker_token}"
gsm_path_prefix="projects/${project}/secrets"
docker_gsm_token="$(
    printf '%s:%s' \
        "${gsm_path_prefix}/private_docker_username/versions/latest" \
        "${gsm_path_prefix}/private_docker_password/versions/latest" \
    | base64_one_line
)"

jq . <<< "${cromwell_sa}" | write_file cromwell-service-account.json
jq . <<< "${centaur_sa}" | write_file cromwell-centaur-service-account.json
jq . <<< "${requester_pays_sa}" | write_file cromwell-centaur-requester-pays-service-account.json
jq . <<< "${google_compute_sa}" | write_file cromwell-centaur-google-compute-service-account.json

write_file dockerhub_provider_config_v1.inc.conf <<EOF
dockerhub {
  token = "${docker_token}"
}
EOF

# Holds no secrets, but defining the LocalDockerSecure backend only when Docker Hub credentials were rendered lets
# hello_private_repo be skipped by anyone who can't read them.
write_file local_provider_docker_secure.conf < "${src_dir}/local_provider_docker_secure.conf.ctmpl"

write_file dockerhub_provider_config_v2.inc.conf <<EOF
dockerhub {
  token = "${docker_token}"
  key-name = "${dockerhub_kms_key_name}"
  auth = "${dockerhub_kms_auth}"
}
EOF

write_file dockerhub_provider_config_v2_usa.inc.conf <<EOF
dockerhub {
  token = "${docker_token}"
  key-name = "${dockerhub_kms_key_name}"
  auth = "user_service_account"
}
EOF

write_file dockerhub_provider_config_v2_google_secret_manager_usa.inc.conf <<EOF
dockerhub {
  # GCP Batch supports both the usual base64-encoded <username>:<password> Docker token format,
  # but also supports the use of Google Secret Manager (GSM). When using GSM the token is still base64
  # encoded but the format becomes
  # <Path to GSM username secret>:<Path to GSM password secret>
  # This test is exercising the GCP Batch Google Secret Manager support.
  token = "${docker_gsm_token}"
  auth = "user_service_account"
}
EOF

# Workflow options embed the cromwell@ key as a JSON string. "read_from_cache": false stops tests that reuse the same
# WDL and inputs from cache hitting; "override_preresolve_for_test" tests pre-resolving a DrsPath to a GcsPath.
cromwell_sa_options() {
    jq --arg sa_json "$(jq --compact-output . <<< "${cromwell_sa}")" "$@" <<< "${cromwell_sa}"
}

cromwell_sa_options '{
    google_compute_service_account: .client_email,
    user_service_account_json: $sa_json,
    google_project: "broad-dsde-cromwell-dev",
    jes_gcs_root: "gs://cloud-cromwell-dev-self-cleaning/cromwell_execution/ci",
    read_from_cache: false
}' | write_file papi_v2_usa.options.json

cromwell_sa_options '{
    google_compute_service_account: .client_email,
    user_service_account_json: $sa_json,
    google_project: "broad-dsde-cromwell-dev",
    gcp_batch_gcs_root: "gs://cloud-cromwell-dev-self-cleaning/cromwell_execution/ci",
    read_from_cache: false,
    override_preresolve_for_test: true
}' | write_file papi_v2_usa_preresolve.options.json

cromwell_sa_options '{
    google_compute_service_account: .client_email,
    user_service_account_json: $sa_json,
    google_project: "broad-dsde-cromwell-dev",
    jes_gcs_root: "gs://cloud-cromwell-dev-self-cleaning/cromwell_execution/ci",
    read_from_cache: false,
    override_preresolve_for_test: true
}' | write_file gcpbatch_papi_v2_usa_preresolve.options.json

cromwell_sa_options '{
    google_compute_service_account: .client_email,
    google_project: .project_id,
    jes_gcs_root: "gs://cloud-cromwell-dev-self-cleaning/cromwell_execution/ci",
    user_service_account_json: $sa_json
}' | write_file papi_v2_gcsa.options.json

cromwell_sa_options '{
    read_from_cache: false,
    user_service_account_json: $sa_json,
    docker_credentials_key_name: $key_name,
    docker_credentials_token: $docker_token
}' --arg key_name "${dockerhub_kms_key_name}" --arg docker_token "${docker_token}" \
    | write_file private_docker_papi_v2_usa.options
