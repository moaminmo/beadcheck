# Contributing

Before opening a pull request:

```sh
cargo fmt --all -- --check
cargo clippy --all-targets --locked -- -D warnings
cargo test --all-targets --locked
```

Changes to material presets or constitutive equations must cite a primary peer-reviewed source or datasheet and include an analytical or regression test in `tests/`.
