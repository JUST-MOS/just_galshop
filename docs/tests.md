# End-user tests

The `tests/` directory holds portable synthetic tests that need no external data. Run them with the following command.

```
python -m unittest discover -s tests -v
```

These tests are separate from the real quickstart example. To exercise the product write path, run the following once on a fresh source checkout, where the target workdir does not yet exist.

```
python -B -I tests/check_quickstart.py examples/quickstart/config.yaml
```

This runs the auto mode twice and checks IDs, finite AB magnitudes, and HDF5 timestamps. Optional FSPS and project-specific imports are blocked. Use a new work directory to repeat the check.
