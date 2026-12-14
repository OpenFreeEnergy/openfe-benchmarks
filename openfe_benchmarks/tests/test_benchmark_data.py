"""
Tests for the benchmark systems module.
"""

import pytest
import json
import logging

from gufe.tokenization import JSON_HANDLER
from openff.units import unit
from openfe import ProteinComponent, LigandNetwork

from openfe_benchmarks.data import (
    BenchmarkData,
    BenchmarkIndex,
    get_data_by_system_name,
    get_data_by_system_group,
    PARTIAL_CHARGE_TYPES,
)
from openfe_benchmarks.scripts.utils import process_sdf


logging.getLogger("gufekey.gufe").setLevel(
    logging.CRITICAL
)  # Too many gufe logs to read pytest output otherwise


def test_list_system_groups_output():
    """Test that BenchmarkIndex lists system groups."""
    index = BenchmarkIndex()
    system_groups = index.list_system_groups()
    assert isinstance(system_groups, list)
    assert all(isinstance(item, str) for item in system_groups)


@pytest.fixture(scope="module")
def system_groups():
    """Fixture to provide all available system groups."""
    index = BenchmarkIndex()
    return index.list_system_groups()


@pytest.mark.parametrize(
    "system_group",
    [system_group for system_group in BenchmarkIndex().list_system_groups()],
)
def test_system_group_systems(system_group):
    """Test that systems in a system group can be retrieved."""
    systems = get_data_by_system_group(system_group)
    assert isinstance(systems, dict)
    assert all(isinstance(system, str) for system, _ in systems.items())
    assert all(isinstance(system, BenchmarkData) for _, system in systems.items())


@pytest.mark.parametrize(
    "system_group, system_name",
    [
        (system_group, system_name)
        for system_group in BenchmarkIndex().list_system_groups()
        for system_name in get_data_by_system_group(system_group)
    ],
)
def test_benchmark_system_initialization(system_group, system_name):
    """Test initialization of all BenchmarkData objects."""
    system = get_data_by_system_name(system_group, system_name)
    assert system is not None
    assert system.system_name == system_name
    assert system.system_group == system_group

    missing_ligand_charges = [
        charge for charge in PARTIAL_CHARGE_TYPES if charge not in system.ligands
    ]
    if missing_ligand_charges:
        pytest.fail(
            f"Missing ligand charge types for {system_name}: {missing_ligand_charges}"
        )

    if system.cofactors:
        missing_cofactor_charges = [
            charge for charge in PARTIAL_CHARGE_TYPES if charge not in system.cofactors
        ]
        if missing_cofactor_charges:
            pytest.fail(
                f"Missing cofactor charge types for {system_name}: {missing_cofactor_charges}"
            )


@pytest.mark.parametrize(
    "system_group, system_name",
    [
        (system_group, system_name)
        for system_group in BenchmarkIndex().list_system_groups()
        for system_name in get_data_by_system_group(system_group)
    ],
)
def test_benchmark_system_components_with_openfe(system_group, system_name):
    """Test loading and validation of BenchmarkData components through OpenFE."""
    system = get_data_by_system_name(system_group, system_name)

    # Validate protein can be loaded with OpenFE
    if system.protein:
        protein = ProteinComponent.from_pdb_file(str(system.protein))
        assert protein.to_rdkit().GetNumAtoms() > 0, (
            f"Protein for {system_group}/{system_name} has no atoms"
        )
        # call the default component validation method to check for common mistakes
        protein.validate()

    # Validate ligands can be loaded with RDKit and converted to OpenFE components
    for charge_type, ligand_path in system.ligands.items():
        ligands = process_sdf(str(ligand_path), return_dict=True)
        assert len(ligands) > 0, (
            f"No valid ligands loaded from {charge_type} for {system_group}/{system_name}"
        )

        # Verify each ligand has atoms
        for i, ligand in enumerate(ligands.values()):
            rdkit_mol = ligand.to_rdkit()
            assert rdkit_mol.GetNumAtoms() > 0, (
                f"Ligand {i + 1} ({charge_type}) for {system_group}/{system_name} has no atoms"
            )
            # call the default component validation method to check for common mistakes
            ligand.validate()

    # Validate cofactors can be loaded with RDKit and converted to OpenFE components
    if system.cofactors:
        for charge_type, cofactor_path in system.cofactors.items():
            cofactors = process_sdf(str(cofactor_path))
            assert len(cofactors) > 0, (
                f"No valid cofactors loaded from {charge_type} for {system_group}/{system_name}"
            )

            # Verify each cofactor has atoms
            for i, cofactor in enumerate(cofactors):
                rdkit_mol = cofactor.to_rdkit()
                assert rdkit_mol.GetNumAtoms() > 0, (
                    f"Cofactor {i + 1} ({charge_type}) for {system_group}/{system_name} has no atoms"
                )
                cofactor.validate()

    # Validate network can be loaded with OpenFE
    if system.ligand_networks:
        for network_name, network_path in system.ligand_networks.items():
            network = LigandNetwork.from_json(file=str(network_path))
            assert hasattr(network, "edges"), (
                f"Network {network_name} for {system_group}/{system_name} has no edges attribute"
            )
            assert len(network.edges) > 0, (
                f"Network {network_name} for {system_group}/{system_name} has no edges"
            )
            assert hasattr(network, "nodes"), (
                f"Network {network_name} for {system_group}/{system_name} has no nodes attribute"
            )
            assert len(network.nodes) > 0, (
                f"Network {network_name} for {system_group}/{system_name} has no nodes"
            )

    # make sure the reference data is present and can be loaded and has dg
    if system.reference_data:
        for ref_name, ref_path in system.reference_data.items():
            with open(ref_path, "r") as f:
                ref_data = json.load(f, cls=JSON_HANDLER.decoder)
            assert isinstance(ref_data, dict), (
                f"Reference data for {system_group}/{system_name} is not a dict"
            )
            for ref_entry in ref_data.values():
                if ref_name.startswith("experimental_"):
                    assert "dg" in ref_entry, (
                        f"Reference data, {ref_name},  for {system_group}/{system_name} missing 'dg' key"
                    )
                    # make sure the units are compatible with kilocalories per mole
                    dg = ref_entry["dg"]
                    assert isinstance(dg, unit.Quantity), (
                        f"'dg' value for {system_group}/{system_name}, {ref_name}, is not a Quantity"
                    )
                    # convert to kcal/mol to check compatibility
                    dg.to("kcal/mol")

                if "solvation_free_energy" in ref_name:
                    ligands = process_sdf(
                        str(system.ligands["no_charges"]), return_dict=True
                    )
                    assert "solute_name" in ref_entry, (
                        f"Reference data for {system_group}/{system_name}, {ref_name} is missing 'solute_name' key"
                    )
                    assert (
                        ref_entry["solute_name"] in ligands
                        or ref_entry["solute_name"] == "water"
                    ), (
                        f"Solute referenced in exp data, {ref_entry['solute_name']}, is not found in ligand.sdf"
                    )
                    assert "solvent_name" in ref_entry, (
                        f"Reference data for {system_group}/{system_name}, {ref_name} is missing 'solvent_name' key"
                    )
                    assert (
                        ref_entry["solvent_name"] in ligands
                        or ref_entry["solvent_name"] == "water"
                    ), (
                        f"Solvent referenced in exp data, {ref_entry['solvent_name']}, is not found in ligand.sdf"
                    )

    # make sure the subset data is present and can be loaded
    if system.subset_data:
        ligands = process_sdf(str(system.ligands["no_charges"]), return_dict=True)
        for subset_name, subset_path in system.subset_data.items():
            with open(subset_path, "r") as f:
                subset = json.load(f)
            assert isinstance(subset, dict), (
                f"Subset data '{subset_name}' for {system_group}/{system_name} is not a dict"
            )
            for entry_key, entry in subset.items():
                assert "solute_name" in entry, (
                    f"Subset entry '{entry_key}' in '{subset_name}' for "
                    f"{system_group}/{system_name} is missing 'solute_name' key"
                )
                assert (
                    entry["solute_name"] in ligands or entry["solute_name"] == "water"
                ), (
                    f"Solute '{entry['solute_name']}' referenced in subset '{subset_name}' "
                    f"for {system_group}/{system_name} is not found in ligands.sdf"
                )
                assert "solvent_name" in entry, (
                    f"Subset entry '{entry_key}' in '{subset_name}' for "
                    f"{system_group}/{system_name} is missing 'solvent_name' key"
                )
                assert (
                    entry["solvent_name"] in ligands or entry["solvent_name"] == "water"
                ), (
                    f"Solvent '{entry['solvent_name']}' referenced in subset '{subset_name}' "
                    f"for {system_group}/{system_name} is not found in ligands.sdf"
                )


class TestErrorHandling:
    """Tests for error handling."""

    def test_nonexistent_system_group(self):
        """Test accessing nonexistent system group."""
        with pytest.raises(ValueError, match="not found"):
            get_data_by_system_name("nonexistent_set", "system")

    def test_nonexistent_system(self):
        """Test accessing nonexistent system in valid group."""
        index = BenchmarkIndex()
        groups = index.list_system_groups()
        if groups:
            with pytest.raises(ValueError, match="not found"):
                get_data_by_system_name(groups[0], "nonexistent_system")

    def test_invalid_set_name_in_get_system_group_data_systems(self):
        """Test get_data_by_system_group with invalid group."""
        with pytest.raises(ValueError, match="not found"):
            get_data_by_system_group("nonexistent_set")


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
