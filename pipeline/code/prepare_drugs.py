from pathlib import Path
import json
import numpy as np
import pandas as pd
root = Path(__file__).resolve().parents[2]
data = pd.read_csv(root / 'work/publication_bootstrap_v1/drug_effects.csv.gz', index_col=0)
lock = json.loads((root / 'outputs/public_review_v9/itcm/common_library_lock.json').read_text())
assert data.shape == (11714,461) and np.isfinite(data.to_numpy()).all()
assert data.index.tolist() == lock['gene_list'] and data.index.is_unique
assert set(map(int,data.columns)) == set(map(int,lock['ids'])) | {100,316,137}
print('Validated fixed preprocessed drug matrix; no live acquisition or raw summary reconstruction.')
