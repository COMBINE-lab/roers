# Changelog

All notable changes to this project are documented here. The format follows
[conventional commits](https://www.conventionalcommits.org); entries are
generated from commit messages by [git-cliff](https://git-cliff.org).

## [1.0.0](https://github.com/COMBINE-lab/roers/compare/v0.4.0...v1.0.0) (2026-08-10)


### ⚠ BREAKING CHANGES

* fix -a t mode, consume grangers 0.6 from crates.io

### Features

* fix -a t mode, consume grangers 0.6 from crates.io ([2372430](https://github.com/COMBINE-lab/roers/commit/2372430f6ed261482c201ca7e1eb0f2b669220d0))


### Bug Fixes

* request the zlib-rs flate2 backend explicitly ([c60e9d2](https://github.com/COMBINE-lab/roers/commit/c60e9d2f7527b0773497fa5f55662694b18208fd))

## [0.5.1](https://github.com/COMBINE-lab/roers/compare/v0.5.0...v0.5.1) (2026-08-10)


### Bug Fixes

* Request the zlib-rs flate2 backend explicitly ([c60e9d2](https://github.com/COMBINE-lab/roers/commit/c60e9d2f7527b0773497fa5f55662694b18208fd))

## [0.5.0](https://github.com/COMBINE-lab/roers/compare/v0.4.0...v0.5.0) (2026-08-10)


### Build & CI

* Add bump_and_publish.sh and a git-cliff config ([bf78588](https://github.com/COMBINE-lab/roers/commit/bf785885dcb98c4586e4c409416fa9e0fdb035c7))

### Documentation

* Add CI, crate-level docs, and expand the README ([706f7cc](https://github.com/COMBINE-lab/roers/commit/706f7cc56f0ddd0dfa87dda1cc21599c99645b10))

### Features

* Fix -a t mode, consume grangers 0.6 from crates.io ([2372430](https://github.com/COMBINE-lab/roers/commit/2372430f6ed261482c201ca7e1eb0f2b669220d0))

## [0.4.0](https://github.com/COMBINE-lab/roers/compare/v0.3.0...v0.4.0) (2025-01-24)


### Features

* Bump to match upstream grangers version ([c9bcb67](https://github.com/COMBINE-lab/roers/commit/c9bcb677c54493d459462d027b382aa90048fafc))
* Bump deps and grangers version ([1cd36df](https://github.com/COMBINE-lab/roers/commit/1cd36dfe2e8f24dede9074b2315dbed11ec75be3))

## [0.3.0](https://github.com/COMBINE-lab/roers/compare/v0.2.0...v0.3.0) (2023-10-28)


### Bug Fixes

* Avoid operations on df and field_columns directly ([1fe4add](https://github.com/COMBINE-lab/roers/commit/1fe4addd41c70326243b0e5ba3312fdf57203eab))

### Features

* Bump all deps ([7df63f4](https://github.com/COMBINE-lab/roers/commit/7df63f4a5d62a94be538fdd7a88724c7d6877eb4))
* Bump grangers dep ([c539cb5](https://github.com/COMBINE-lab/roers/commit/c539cb57d4ad90e9c74165602c57f710e1c59a2c))
* Bump grangers dep ([442c7c4](https://github.com/COMBINE-lab/roers/commit/442c7c4294ceb5debc6ce5a14aad8b6b5a517fa5))

## [0.1.0](https://github.com/COMBINE-lab/roers/releases/tag/v0.1.0) (2023-06-13)


### Bug Fixes

* Fix gname2id df bug ([2ac9930](https://github.com/COMBINE-lab/roers/commit/2ac99300fb4c169c5862f085f54608e235af0587))
* Return Vec<&str> rather than Vec<String> ([4f26996](https://github.com/COMBINE-lab/roers/commit/4f269962f1325d8c293585329e06f5ed04ffc5ab))

### Features

* Remove duplicates from t2g output ([6f9cd38](https://github.com/COMBINE-lab/roers/commit/6f9cd3892114e904945476fe2a3ffe87f9be65c6))
