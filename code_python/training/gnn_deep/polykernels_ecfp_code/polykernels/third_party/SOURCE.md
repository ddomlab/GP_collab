# Third-party code

## collab_gpshap.py

The collaborator's GP-SHAP (grouped stochastic Shapley values for GP posteriors), copied
byte for byte so our models can be explained with exactly their method.

- Repository: https://github.com/ddomlab/GP_collab
- File: `code_python/training/gpSHAP.py`
- Commit: `ab6019ab9a19008e8100d866c66468643d32d1dc` (2026-12-09)
- sha256: `a15bf603abaae42518d7b3eceab5e0b92801886244aa17afcd5de659a7a11b4b`

Do not edit it: `tests/test_collab_gpshap.py` checks the hash. To update, copy the new
version and record its commit and hash here. `scripts/analyze_gpshap_collab.py` calls it the
way their `GPytorch_kernel_mix._get_SHAP` does.
