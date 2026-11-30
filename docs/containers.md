# TrioMendelian: Containers

Use `-profile docker` to run with containers. Before a small variant analysis or BED stratification, follow the [build instructions](../docker/xy-tools/README.md) to create `triomendelian:local`.

The [container configuration](../conf/containers.config) lists the images used by each analysis step. See the [image lock file](images.lock.txt) for image identifiers and `pipeline_info/versions.yml` for versions recorded during a run.
