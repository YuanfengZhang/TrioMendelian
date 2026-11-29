# TrioMendelian: Containers

Use `-profile docker` to run with containers. Before a small variant analysis, follow the [build instructions](../docker/xy-tools/README.md) to create `triomendelian:local`. To use a different build of the evaluator image, set `--xy-tools-image` to an image accessible to the executor.

The [container configuration](../conf/containers.config) lists the images used by each analysis step. See the [image lock file](images.lock.txt) for image identifiers and `pipeline_info/versions.yml` for versions recorded during a run.
