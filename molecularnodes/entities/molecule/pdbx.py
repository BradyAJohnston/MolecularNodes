import itertools
import re
from io import BytesIO, StringIO
from pathlib import Path
import biotite.structure as struc
import biotite.structure.io.pdbx as pdbx
import numpy as np
from biotite import InvalidFileError
from .reader import ReaderBase


class MultipleStructuresError(InvalidFileError):
    """The file holds more than one structure in separate data blocks, so the
    block to read has to be chosen. The candidates are in ``blocks``."""

    def __init__(self, blocks: list[str]):
        self.blocks = blocks
        super().__init__(
            f"The file contains {len(blocks)} structures in separate data blocks"
            f" ({', '.join(blocks)}); choose one with `data_block`."
        )


def structure_blocks(file: pdbx.CIFFile | pdbx.BinaryCIFFile) -> list[str]:
    """Names of the data blocks that contain atoms, either as a structure
    (``atom_site``) or as a chemical component (``chem_comp_atom``)."""
    return [
        name
        for name, block in file.items()
        if "atom_site" in block or "chem_comp_atom" in block
    ]


class PDBXReader(ReaderBase[pdbx.CIFFile | pdbx.BinaryCIFFile]):
    def __init__(
        self,
        file_path: str | Path | BytesIO | StringIO,
        data_block: str | None = None,
    ):
        self._data_block = data_block
        self._extra_annotations = {
            "sec_struct": self._get_secondary_structure,
            "entity_id": self._get_entity_id,
        }
        self._extra_fields = ["b_factor", "occupancy", "atom_id", "charge"]
        super().__init__(file_path)

    def read(self, file_path) -> pdbx.CIFFile | pdbx.BinaryCIFFile:
        if isinstance(file_path, BytesIO):
            suffix = ".bcif"
        elif isinstance(file_path, StringIO):
            suffix = ".cif"
        else:
            suffix = Path(file_path).suffix
        match suffix:
            case ".cif":
                # biotite only recognises tags that start the line, but some
                # writers (e.g. Phenix) indent the tags under `loop_`
                if isinstance(file_path, StringIO):
                    text = file_path.read()
                else:
                    text = Path(file_path).read_text()
                file = pdbx.CIFFile.deserialize(
                    re.sub(r"^[ \t]+(?=_)", "", text, flags=re.MULTILINE)
                )
            case ".bcif":
                file = pdbx.BinaryCIFFile.read(file_path)
            case _:
                raise NotImplementedError(f"File type {suffix} not supported.")
        return self._select_block(file)

    def _select_block(self, file):
        """Narrow a multi-block file down to the one block to read, so the rest
        of the reader can use ``file.block``.

        Blocks without atoms (e.g. the restraint blocks Phenix appends after the
        model) are ignored. When several blocks hold atoms and no ``data_block``
        was given, a ``MultipleStructuresError`` lists them.
        """
        if self._data_block is not None:
            if self._data_block not in file:
                raise InvalidFileError(
                    f"No data block '{self._data_block}' in the file; it has"
                    f" {', '.join(file.keys())}."
                )
            name = self._data_block
        elif len(file) <= 1:
            return file
        else:
            blocks = structure_blocks(file)
            if len(blocks) > 1:
                raise MultipleStructuresError(blocks)
            # no block with atoms: keep the first so the error raised when
            # reading it still describes the file's contents
            name = blocks[0] if blocks else next(iter(file.keys()))
        return type(file)({name: file[name]})

    def get_structure(
        self, model: int | None = None, include_bonds: bool = True
    ) -> struc.AtomArray | struc.AtomArrayStack:
        try:
            self._ensure_group_pdb()
            array = pdbx.get_structure(
                self.file,
                model=model,
                extra_fields=self._extra_fields,
                use_author_fields=True,
            )
        except InvalidFileError:
            array = self._get_component()

        if include_bonds and not array.bonds:
            array.bonds = struc.connect_via_residue_names(array, inter_residue=True)

        return array

    def _get_component(self) -> struc.AtomArray:
        """Fall back to reading the file as a chemical component (e.g. a CCD
        ligand definition), raising an error that says what the file actually
        contains when there are no atoms to read at all."""
        block = self.file.block
        if block.get("chem_comp_atom") is None:
            if block.get("refln") is not None or block.get("diffrn_reflns") is not None:
                raise InvalidFileError(
                    "This is a crystallographic structure factor file (reflection"
                    " data) and contains no atomic coordinates. Download the"
                    " PDBx/mmCIF coordinate file for this entry instead."
                )
            raise InvalidFileError(
                "No atomic coordinates found in the file: it has no 'atom_site'"
                " or 'chem_comp_atom' category."
            )
        return pdbx.get_component(self.file)

    def _ensure_group_pdb(self) -> None:
        """Default a missing ``group_PDB`` column to ``ATOM``.

        The column is optional in the mmCIF spec and some writers (e.g. gemmi)
        omit it, but ``pdbx.get_structure`` requires it to set the ``hetero``
        annotation.
        """
        atom_site = self.file.block.get("atom_site")
        if atom_site is not None and "group_PDB" not in atom_site:
            atom_site["group_PDB"] = np.full(atom_site.row_count, "ATOM")

    def _model_values(self):
        n_models, n_atoms = self.array.coord.shape[:2]
        atom_site = self.file.block["atom_site"]
        if atom_site.row_count == n_models * n_atoms:
            # every row of `atom_site` is an atom of the stack, in model order,
            # so the columns are the values of each model
            columns = {"b_factor": "B_iso_or_equiv", "occupancy": "occupancy"}
            return {
                name: atom_site[column].as_array(np.float32).reshape(n_models, n_atoms)
                for name, column in columns.items()
                if column in atom_site
            }
        # alternate locations were filtered out of the stack: read each model
        # with the same filtering. Each read parses the whole category
        models = [
            pdbx.get_structure(
                self.file,
                model=i,
                extra_fields=["b_factor", "occupancy"],
                use_author_fields=True,
            )
            for i in range(1, n_models + 1)
        ]
        return self._stack_model_values(models)

    def _assemblies(self):
        return CIFAssemblyParser(self.file).get_assemblies()

    def entity_ids(self):
        """Entity labels, in `entity` category order — the same order that
        `_get_entity_id` numbers the per-atom `entity_id` attribute with."""
        entity = self.file.block.get("entity")
        if entity is None:
            return None
        description = entity.get("pdbx_description")
        if description is None:
            return [f"Entity {eid}" for eid in entity["id"].as_array(str)]
        return description.as_array(str).tolist()

    @staticmethod
    def _get_entity_id(array, file):
        """Per-atom entity index into the `entity` category, so the integers
        line up with the labels returned by `entity_ids`."""
        block = file.block
        entity_order = {
            eid: i for i, eid in enumerate(block["entity"]["id"].as_array(str))
        }

        # archive-quality files annotate every atom with its entity directly
        atom_site = block["atom_site"]
        if "label_entity_id" in atom_site:
            per_atom = atom_site["label_entity_id"].as_array(str)
            return np.array([entity_order.get(eid, -1) for eid in per_atom], int)

        # otherwise map polymer entities via their chains and non-polymer
        # entities (ligands, waters) via their residue names
        chain_lookup = {}
        poly = block.get("entity_poly")
        if poly is not None:
            for eid, chain_str in zip(
                poly["entity_id"].as_array(str),
                poly["pdbx_strand_id"].as_array(str),
            ):
                for chain in chain_str.split(","):
                    chain_lookup[chain] = entity_order.get(eid, -1)

        res_lookup = {}
        nonpoly = block.get("pdbx_entity_nonpoly")
        if nonpoly is not None:
            for eid, comp in zip(
                nonpoly["entity_id"].as_array(str),
                nonpoly["comp_id"].as_array(str),
            ):
                res_lookup[comp] = entity_order.get(eid, -1)

        return np.array(
            [
                res_lookup.get(res, chain_lookup.get(chain, -1))
                if het
                else chain_lookup.get(chain, res_lookup.get(res, -1))
                for res, chain, het in zip(array.res_name, array.chain_id, array.hetero)
            ],
            int,
        )

    @staticmethod
    def _get_secondary_structure(array, file):
        """
        Get secondary structure information for the array from the file.

        Parameters
        ----------
        array : numpy array
            The array for which secondary structure information is to be retrieved.
        file : object
            The file object containing the secondary structure information.

        Returns
        -------
        numpy array
            A numpy array of secondary structure information, where each element is either 0, 1, 2, or 3.
            - 0: Not a peptide
            - 1: Alpha helix
            - 2: Beta sheet
            - 3: Loop

        Raises
        ------
        KeyError
            If the 'struct_conf' category is not found in the file.
        """

        # get the annotations for the struc_conf category. Provides start and end
        # residues for the annotations. For most files this will only contain the
        # alpha helices, but will sometimes contain also other secondary structure
        # information such as in AlphaFold predictions

        conf = file.block.get("struct_conf")
        if conf:
            starts = conf["beg_auth_seq_id"].as_array().astype(int)
            ends = conf["end_auth_seq_id"].as_array().astype(int)
            chains = conf["end_auth_asym_id"].as_array().astype(str)
            id_label = conf["id"].as_array().astype(str)
        else:
            starts = np.empty(0, dtype=int)
            ends = np.empty(0, dtype=int)
            chains = np.empty(0, dtype=str)
            id_label = np.empty(0, dtype=int)

        # most files will have a separate category for the beta sheets
        # this can just be appended to the other start / end / id and be processed
        # as normalquit
        sheet = file.block.get("struct_sheet_range")
        if sheet:
            starts = np.append(starts, sheet["beg_auth_seq_id"].as_array().astype(int))
            ends = np.append(ends, sheet["end_auth_seq_id"].as_array().astype(int))
            chains = np.append(chains, sheet["end_auth_asym_id"].as_array().astype(str))
            id_label = np.append(id_label, np.repeat("STRN", len(sheet["id"])))

        if not conf and not sheet:
            raise KeyError

        # convert the string labels to integer representations of the SS
        # AH: 1, BS: 2, LOOP: 3

        id_int = np.array([_ss_label_to_int(label) for label in id_label], int)

        # create a lookup dictionary that enables lookup of secondary structure
        # based on the chain_id and res_id values

        lookup = dict()
        for chain in np.unique(chains):
            arrays = []
            mask = chain == chains
            start_sub = starts[mask]
            end_sub = ends[mask]
            id_sub = id_int[mask]

            for start, end, id in zip(start_sub, end_sub, id_sub):
                idx = np.arange(start, end + 1, dtype=int)
                arr = np.zeros((len(idx), 2), dtype=int)
                arr[:, 0] = idx
                arr[:, 1] = 3
                arr[:, 1] = id
                arrays.append(arr)

            lookup[chain] = dict(np.vstack(arrays).tolist())

        # use the lookup dictionary to get the SS annotation based on the chain_id and res_id
        secondary_structure = np.zeros(len(array.chain_id), int)
        for i, (chain, res) in enumerate(zip(array.chain_id, array.res_id)):
            try:
                secondary_structure[i] = lookup[chain].get(res, 3)
            except KeyError:
                secondary_structure[i] = 0

        # assign SS to 0 where not peptide
        secondary_structure[~struc.filter_amino_acids(array)] = 0
        return secondary_structure


def _ss_label_to_int(label):
    if "HELX" in label:
        return 1
    elif "STRN" in label:
        return 2
    else:
        return 3


class CIFAssemblyParser:
    # Implementation adapted from ``biotite.structure.io.pdbx.convert``

    def __init__(self, file_cif):
        self._file = file_cif

    def list_assemblies(self):
        return list(pdbx.list_assemblies(self._file).keys())

    def get_transformations(self, assembly_id):
        assembly_gen_category = self._file.block["pdbx_struct_assembly_gen"]

        struct_oper_category = self._file.block["pdbx_struct_oper_list"]

        if assembly_id not in assembly_gen_category["assembly_id"].as_array(str):
            raise KeyError(f"File has no Assembly ID '{assembly_id}'")

        # Extract all possible transformations indexed by operation ID
        transformation_dict = _extract_matrices(struct_oper_category)

        # Get necessary transformations and the affected chain IDs
        # NOTE: The chains given here refer to the `label_asym_id` field
        # of the `atom_site` category
        # However, by default `PDBxFile` uses the `auth_asym_id` as
        # chain ID
        matrices = []
        pdb_model_num = -1
        for id, op_expr, asym_id_expr in zip(
            assembly_gen_category["assembly_id"].as_array(str),
            assembly_gen_category["oper_expression"].as_array(str),
            assembly_gen_category["asym_id_list"].as_array(str),
        ):
            pdb_model_num += 1
            # Find the operation expressions for given assembly ID
            # We already asserted that the ID is actually present
            if id != assembly_id:
                continue

            operations = _parse_operation_expression(op_expr)

            affected_chain_ids = asym_id_expr.split(",")

            for operation in operations:
                matrices.append(
                    {
                        "chain_ids": affected_chain_ids,
                        "matrix": _compose_operation(
                            transformation_dict, operation
                        ).tolist(),
                        "pdb_model_num": pdb_model_num,
                    }
                )

        return matrices

    def get_assemblies(self):
        assembly_dict = {}
        # no assembly records is not an error, just a structure without assemblies
        if "pdbx_struct_assembly" not in self._file.block:
            return assembly_dict
        for assembly_id in self.list_assemblies():
            assembly_dict[assembly_id] = self.get_transformations(assembly_id)

        return assembly_dict


def _extract_matrices(category, scale=True):
    matrix_columns = [
        "matrix[1][1]",
        "matrix[1][2]",
        "matrix[1][3]",
        "vector[1]",
        "matrix[2][1]",
        "matrix[2][2]",
        "matrix[2][3]",
        "vector[2]",
        "matrix[3][1]",
        "matrix[3][2]",
        "matrix[3][3]",
        "vector[3]",
    ]

    columns = [category[name].as_array().astype(float) for name in matrix_columns]
    n = 4 if scale else 3
    matrices = np.zeros((len(columns[0]), n, 4), float)
    if scale:
        matrices[:, 3, 3] = 1.0

    col_mask = np.tile((0, 1, 2, 3), 3)
    row_mask = np.repeat((0, 1, 2), 4)
    for column, coli, rowi in zip(columns, col_mask, row_mask):
        matrices[:, rowi, coli] = column

    return dict(zip(category["id"].as_array(str), matrices))


def _compose_operation(transformation_dict, operation):
    """
    Combine the steps of one operation, given in the order they are applied,
    into a single 4x4 matrix.
    """
    matrix = transformation_dict[operation[0]]
    for op_id in operation[1:]:
        matrix = transformation_dict[op_id] @ matrix
    return matrix


def _parse_operation_expression(expression):
    """
    Get successive operation steps (IDs) for the given
    ``oper_expression``.
    Form the cartesian product, if necessary.

    Each parenthesised group is one set of operation IDs, and the groups are
    applied from right to left (``_pdbx_struct_assembly_gen.oper_expression``
    in the PDBx/mmCIF dictionary). Adapted from biotite's
    ``biotite.structure.io.pdbx.convert._parse_operation_expression``.
    """
    # Split groups by parentheses:
    # use the opening parenthesis as delimiter
    # and just remove the closing parenthesis
    expressions_per_step = expression.replace(")", "").split("(")
    expressions_per_step = [e for e in expressions_per_step if len(e) > 0]
    # Important: Operations are applied from right to left
    expressions_per_step.reverse()

    operations = []
    for one_step_expr in expressions_per_step:
        one_step_op_ids = []
        for expr in one_step_expr.split(","):
            if "-" in expr:
                # Range of operation IDs, they must be integers
                first, last = expr.split("-")
                one_step_op_ids.extend(
                    str(id) for id in range(int(first), int(last) + 1)
                )
            else:
                # Single operation ID
                one_step_op_ids.append(expr)
        operations.append(one_step_op_ids)

    # Cartesian product of operations
    return list(itertools.product(*operations))
