#!/usr/bin/env python3

import sys
import anndata
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

def convert_h5seurat_to_h5ad(h5seurat_path, h5ad_output_path):
    """
    Converts an .h5Seurat file to an .h5ad (AnnData) file.

    This script is designed to robustly extract data from .h5Seurat files,
    including main expression matrix (.X), layers, dimensionality reductions,
    and metadata (obs, var). It handles common structural variations in .h5Seurat
    files, such as sparse/dense matrix formats and variations in how cell IDs,
    gene names, and spatial coordinates are stored.

    Args:
        h5seurat_path (str): Path to the input .h5Seurat file.
        h5ad_output_path (str): Path to save the output .h5ad file.
    """
    print(f"Starting conversion of {h5seurat_path} to {h5ad_output_path}")

    try:
        f_h5seurat = h5py.File(h5seurat_path, 'r')
    except Exception as e:
        print(f"Error: Could not open H5Seurat file '{h5seurat_path}'. Reason: {e}", file=sys.stderr)
        sys.exit(1)

    adata = None # Initialize adata object

    try:
        # --- 1. Identify Main Assay ---
        # Assuming 'Spatial.008um' as the main assay based on prior debugging
        main_assay_name = 'Spatial.008um'
        assay_group_path = f'assays/{main_assay_name}'

        if assay_group_path not in f_h5seurat:
            print(f"Error: Assay group '{assay_group_path}' not found in H5Seurat file.", file=sys.stderr)
            sys.exit(1)

        assay_group = f_h5seurat[assay_group_path]

        # --- Helper function to load matrices (sparse or dense) ---
        def _load_matrix(h5_item):
            """Loads data from an HDF5 item, handling both sparse (CSC) and dense formats."""
            if isinstance(h5_item, h5py.Group) and \
               all(key in h5_item for key in ['data', 'indices', 'indptr']):
                # It's a sparse matrix in CSC format
                mat_data = h5_item['data'][:]
                mat_indices = h5_item['indices'][:]
                mat_indptr = h5_item['indptr'][:]

                # Seurat stores dims as [N_features, N_cells] for CSC
                original_sparse_shape = h5_item.attrs.get('dims', (mat_indices.max() + 1, len(mat_indptr) - 1)).tolist()

                csc_mat = sp.csc_matrix((mat_data, mat_indices, mat_indptr), shape=original_sparse_shape)
                return csc_mat.T.tocsr() # Transpose to CSR (cells x features) for AnnData

            elif isinstance(h5_item, h5py.Dataset):
                # It's a dense dataset
                return h5_item[:]
            else:
                return None

        # --- 2. Load Main Expression Matrix (X) and Layers ---
        x_matrix = None
        main_layer_name = None
        layers_to_add = {}

        layers_group_path = f'{assay_group_path}/layers'
        if layers_group_path in f_h5seurat:
            layers_group = f_h5seurat[layers_group_path]
            layer_keys = list(layers_group.keys())
            print(f"Found layers: {layer_keys}")

            # Prioritize 'data' for .X, fallback to 'counts'
            if 'data' in layer_keys:
                print("Loading 'data' layer for .X...")
                x_matrix = _load_matrix(layers_group['data'])
                main_layer_name = 'data'
            elif 'counts' in layer_keys:
                print("Loading 'counts' layer for .X...")
                x_matrix = _load_matrix(layers_group['counts'])
                main_layer_name = 'counts'
            else:
                print("Warning: Neither 'data' nor 'counts' found in layers. AnnData.X will be empty.")
                x_matrix = sp.csr_matrix((0,0)) # Create empty matrix if no main layer

            # Load other layers
            for layer_key in layer_keys:
                if layer_key != main_layer_name:
                    layer_data = _load_matrix(layers_group[layer_key])
                    if layer_data is not None:
                        # Transpose if dense layer is (features, cells)
                        if layer_data.shape[0] != x_matrix.shape[0] and layer_data.shape[1] == x_matrix.shape[0]:
                             layer_data = layer_data.T

                        if layer_data.shape == x_matrix.shape:
                            # Rename 'scale.data' to 'scaled_data' for AnnData convention
                            if layer_key == 'scale.data':
                                layers_to_add['scaled_data'] = layer_data
                            else:
                                layers_to_add[layer_key] = layer_data
                        else:
                            # Specific message for scaled_data with subsetted features
                            if layer_key == 'scale.data' and layer_data.shape[0] == x_matrix.shape[0] and layer_data.shape[1] < x_matrix.shape[1]:
                                print(f"Note: Layer '{layer_key}' has shape {layer_data.shape} (subsetted features) and cannot be added to .layers. Skipping.")
                            else:
                                print(f"Warning: Layer '{layer_key}' has shape {layer_data.shape} which does not match main data shape {x_matrix.shape}. Skipping.")
        else:
            print("Warning: No 'layers' group found for the main assay. AnnData.X will be empty.")
            x_matrix = sp.csr_matrix((0,0))

        # Ensure X matrix is valid before proceeding
        if x_matrix is None or x_matrix.shape[0] == 0:
            print("Error: Main expression matrix is empty or could not be loaded. Cannot create AnnData object. Exiting.", file=sys.stderr)
            sys.exit(1)

        # --- 3. Extract Gene Names (var_names) ---
        gene_names = []
        # Attempt to read from primary 'features' dataset
        gene_names_path_main = f'{assay_group_path}/features'
        if gene_names_path_main in f_h5seurat and isinstance(f_h5seurat[gene_names_path_main], h5py.Dataset):
            temp_gene_names = f_h5seurat[gene_names_path_main][()]
            if isinstance(temp_gene_names, np.ndarray) and temp_gene_names.dtype.kind == 'S':
                gene_names = temp_gene_names.astype(str).tolist()
            elif isinstance(temp_gene_names, np.ndarray) and temp_gene_names.dtype.kind == 'O':
                 gene_names = [s.decode('utf-8') if isinstance(s, bytes) else str(s) for s in temp_gene_names]
            elif isinstance(temp_gene_names, (bytes, str)):
                gene_names = [temp_gene_names.decode('utf-8') if isinstance(temp_gene_names, bytes) else str(temp_gene_names)]
            else: # Fallback for unexpected types
                gene_names = [str(x) for x in temp_gene_names.flatten()] if isinstance(temp_gene_names, np.ndarray) else [str(temp_gene_names)]

            if len(gene_names) != x_matrix.shape[1]:
                print(f"Warning: Gene names from '{gene_names_path_main}' had unexpected count {len(gene_names)}. Trying fallback path.")
                gene_names = [] # Reset to trigger fallback

        # Fallback to meta.data/var.features if primary path failed
        if not gene_names:
            gene_names_path_meta = f'{assay_group_path}/meta.data/var.features'
            if gene_names_path_meta in f_h5seurat and isinstance(f_h5seurat[gene_names_path_meta], h5py.Dataset):
                gene_names = f_h5seurat[gene_names_path_meta][:].astype(str).tolist()
                print(f"Read {len(gene_names)} gene names from '{gene_names_path_meta}'.")
            else:
                print(f"Warning: Gene names dataset not found at '{gene_names_path_meta}'. Using generic indices.")
                gene_names = [str(i) for i in range(x_matrix.shape[1])]

        if x_matrix.shape[1] != len(gene_names):
            print(f"Error: Number of columns in X ({x_matrix.shape[1]}) does not match number of gene names ({len(gene_names)}). Exiting.", file=sys.stderr)
            sys.exit(1)

        # --- 4. Create AnnData object (initial) ---
        adata = anndata.AnnData(X=x_matrix, var=pd.DataFrame(index=gene_names))
        adata.var_names_make_unique()
        print("Ensured gene names (.var_names) are unique.")

        # --- 5. Extract Cell IDs (obs_names) and Cell/Gene Metadata (obs, var) ---
        cell_ids = []
        # Explicitly NOT using 'assays/Spatial.008um/cells' for obs_names based on h5dump output.
        # It appears to contain integer data, not unique cell identifiers.

        # Attempt to read cell IDs from meta.data/_index (if present and correct length)
        meta_data_group_path = f'{assay_group_path}/meta.data'
        gene_meta_data = {} # Will store gene-level metadata here

        if meta_data_group_path in f_h5seurat and isinstance(f_h5seurat[meta_data_group_path], h5py.Group):
            meta_data_group = f_h5seurat[meta_data_group_path]

            if '_index' in meta_data_group and isinstance(meta_data_group['_index'], h5py.Dataset):
                idx_data = meta_data_group['_index'][:]
                if len(idx_data) == adata.shape[0]: # Matches cell count -> potential cell IDs
                    cell_ids = idx_data.astype(str).tolist()
                    print(f"Read {len(cell_ids)} cell IDs from meta.data/_index.")
                elif len(idx_data) == adata.shape[1]: # Matches gene count -> gene metadata
                    gene_meta_data['original_var_index'] = idx_data.astype(str) # Renamed to avoid '_index'
                    print(f"Loaded 'original_var_index' (from meta.data/_index) as gene metadata.")
                else:
                    print(f"Note: meta.data/_index has length {len(idx_data)}, which does not match cell count or gene count. Skipping as ID source.")

        if cell_ids:
            adata.obs_names = cell_ids
        else:
            print(f"Warning: Could not find unique cell IDs. Using generic 'cell_X' IDs.")
            adata.obs_names = [f'cell_{i}' for i in range(adata.shape[0])]

        # Populate cell_meta_data and gene_meta_data dictionaries from meta.data group
        cell_meta_data = {}
        if meta_data_group_path in f_h5seurat and isinstance(f_h5seurat[meta_data_group_path], h5py.Group):
            meta_data_group = f_h5seurat[meta_data_group_path]
            for key in meta_data_group.keys():
                dataset = meta_data_group[key]
                if isinstance(dataset, h5py.Dataset):
                    if key == 'var.features' or (key == '_index' and len(dataset) != adata.shape[0]):
                        continue # Skip var.features (already handled) or _index if it's not cell IDs

                    col_data = dataset[:]
                    if col_data.dtype.kind == 'S':
                        col_data = col_data.astype(str)
                    elif col_data.dtype.kind == 'O':
                        col_data = np.array([x.decode('utf-8') if isinstance(x, bytes) else x for x in col_data])

                    if len(col_data) == adata.shape[0]: # Matches cell count
                        cell_meta_data[key] = col_data
                    elif len(col_data) == adata.shape[1]: # Matches gene count
                        if key != '_index': # _index already handled as original_var_index
                            gene_meta_data[key] = col_data
                    else:
                        print(f"Note: Meta-data column '{key}' has length {len(col_data)}, which does not match cell or gene count. Skipping.")

            if cell_meta_data:
                adata.obs = pd.DataFrame(cell_meta_data, index=adata.obs_names).reindex(adata.obs_names)
                print(f"Loaded {len(adata.obs.columns)} columns of cell metadata into .obs.")
            else:
                print("No suitable cell metadata columns found. .obs will be empty except for index.")
                adata.obs = pd.DataFrame(index=adata.obs_names)

            if gene_meta_data:
                temp_var_df = pd.DataFrame(gene_meta_data, index=adata.var_names)
                adata.var = adata.var.merge(temp_var_df, left_index=True, right_index=True, how='left')
                print(f"Loaded {len(temp_var_df.columns)} columns of gene metadata into .var.")
            else:
                print("No additional gene metadata columns found beyond .var_names.")
        else:
            print("Warning: No 'meta.data' group found for the main assay. .obs and .var (beyond .var_names) will be empty.")
            adata.obs = pd.DataFrame(index=adata.obs_names)


        # --- 6. Add Layers (after adata is created) ---
        for layer_name, layer_mat in layers_to_add.items():
            # Already checked for shape match during initial loading; just add them
            adata.layers[layer_name] = layer_mat
            print(f"Added layer '{layer_name}' with shape {layer_mat.shape}.")


        # --- 7. Extract Dimensionality Reductions (obsm) ---
        reductions_group_path = 'reductions'
        if reductions_group_path in f_h5seurat:
            reductions_group = f_h5seurat[reductions_group_path]
            for reduction_key in reductions_group.keys():
                reduction_subgroup = reductions_group[reduction_key]

                # Common paths for embeddings
                embedding_paths_to_try = ['cell.embeddings', 'embeddings', 'data']

                for emb_key in embedding_paths_to_try:
                    if emb_key in reduction_subgroup and isinstance(reduction_subgroup[emb_key], h5py.Dataset):
                        embeddings = reduction_subgroup[emb_key][:]

                        # Transpose if embeddings are (dims, cells)
                        if embeddings.shape[0] != adata.shape[0] and embeddings.shape[1] == adata.shape[0]:
                            embeddings = embeddings.T

                        if embeddings.shape[0] == adata.shape[0] and np.issubdtype(embeddings.dtype, np.number):
                            adata.obsm[f'X_{reduction_key.replace(".", "_")}'] = embeddings
                            print(f"Added reduction: X_{reduction_key.replace('.', '_')} with shape {embeddings.shape}")
                            break # Found embeddings for this reduction, move to next reduction_key
                        else:
                            print(f"Note: Reduction '{reduction_key}/{emb_key}' has inconsistent shape or dtype {embeddings.dtype}. Skipping.")
        else:
            print("Note: No 'reductions' group found. No dimensionality reductions added to .obsm.")

        # --- 8. Extract Spatial Coordinates (obsm['spatial']) ---
        spatial_coords_found = False
        if 'images' in f_h5seurat:
            images_group = f_h5seurat['images']
            # Broaden search for spatial coordinates under 'images' group and its sub-groups
            potential_spatial_paths = []
            for img_name in images_group.keys():
                # Paths within specific image sub-groups
                potential_spatial_paths.append(f'images/{img_name}/spatial')
                potential_spatial_paths.append(f'images/{img_name}/coordinates')
            # Paths directly under 'images'
            potential_spatial_paths.append('images/spatial')
            potential_spatial_paths.append('images/centroids')

            for spatial_path in potential_spatial_paths:
                if spatial_path in f_h5seurat and isinstance(f_h5seurat[spatial_path], h5py.Dataset):
                    coords_data = f_h5seurat[spatial_path][:]

                    # Transpose if coordinates are (dims, cells)
                    if coords_data.shape[0] < coords_data.shape[1] and coords_data.shape[1] == adata.shape[0]:
                        coords_data = coords_data.T

                    # Ensure coordinates match cell count and have at least 2 dimensions
                    if coords_data.shape[0] == adata.shape[0] and coords_data.shape[1] >= 2 and np.issubdtype(coords_data.dtype, np.number):
                        adata.obsm['spatial'] = coords_data
                        print(f"Added spatial coordinates from {spatial_path} with shape {coords_data.shape}")
                        spatial_coords_found = True
                        break
                    else:
                        print(f"Note: Spatial coordinates at {spatial_path} have inconsistent shape {coords_data.shape} or non-numeric type. Skipping.")
                if spatial_coords_found:
                    break # Found coordinates, no need to check other paths
            if not spatial_coords_found:
                print("Note: No suitable spatial coordinates found under 'images' group or known sub-paths.")
        else:
            print("Note: No 'images' group found for spatial coordinates.")

        # --- Final data type cleanup and save ---
        adata.obs_names = adata.obs_names.astype(str)
        adata.var_names = adata.var_names.astype(str)

        # Remove any NaN or empty string column names from obs
        adata.obs = adata.obs.loc[:, adata.obs.columns.notna()]
        adata.obs = adata.obs.loc[:, adata.obs.columns != '']

        # Convert boolean-like strings/objects to actual booleans in .obs
        for col in adata.obs.columns:
            if adata.obs[col].dtype == 'object':
                try:
                    # Attempt to convert to numeric if possible
                    adata.obs[col] = pd.to_numeric(adata.obs[col], errors='ignore')
                except:
                    pass # Ignore if not convertible to numeric
            # If still object type, check for boolean-like strings
            if adata.obs[col].dtype == 'object' and \
               all(x in ['TRUE', 'FALSE', True, False, None, np.nan] for x in adata.obs[col].unique()):
                 adata.obs[col] = adata.obs[col].replace({'TRUE': True, 'FALSE': False}).astype('bool')

        adata.write(h5ad_output_path)
        print("Conversion complete and H5AD file saved.")

    except Exception as e:
        print(f"An unexpected error occurred during conversion: {e}", file=sys.stderr)
        import traceback
        traceback.print_exc(file=sys.stderr)
        sys.exit(1)
    finally:
        f_h5seurat.close()
        # print("H5Seurat file closed.") # Removed as the context manager handles this implicitly for f_h5seurat.close()

# This is the crucial part that was missing or truncated!
if __name__ == "__main__":
    if len(sys.argv) < 3:
        print("Usage: python h5seurat_to_h5ad_converter.py <h5seurat_input_path> <h5ad_output_path>")
        sys.exit(1)

    h5seurat_input = sys.argv[1]
    h5ad_output = sys.argv[2]

    convert_h5seurat_to_h5ad(h5seurat_input, h5ad_output)