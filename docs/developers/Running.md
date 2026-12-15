In order to run a Cromwell instance locally, there are the some prerequisites:
- Have docker and IntelliJ installed
- Start a local mysql instance by running `./scripts/local-docker-database/start_mysql_docker.sh`
- Run `sbt renderCiResources` to generate the configuration files in `target/ci/resources`. It reads secrets from Google Secret Manager in `broad-dsde-cromwell-dev` with your `gcloud` login, which needs `roles/secretmanager.secretAccessor` on the secrets listed in `src/ci/bin/render_ci_secrets.sh`

To run the backend locally, set up your preferred run configuration. 
More information on backends can be found [here](Backend.md)
![](select-run-config.png)

If you've created a new config, you may need to edit your run configuration to point to the correct config file or edit the environment variables.
Example for batch:
![](edit-run-config.png)


Upon startup, the Cromwell swagger will be available at `http://localhost:8000`.
(You can change the port and other configurations by following [these instructions](../Configuring.md)

**Note**: To verify that workflows are being submitted to the correct backend, look for logs  with `Call-to-Backend assignments` and check that the tasks are being directed to `-> GCPBATCH`.