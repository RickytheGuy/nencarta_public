"""Leaving out the streams without usable flow statistics (nencarta.tasks.filter_streams_without_reanalysis)."""
from types import SimpleNamespace

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
from shapely.geometry import LineString

from nencarta.tasks import filter_streams_without_reanalysis
from nencarta.tasks.move_streams import _with_usable_flows


def streams(*reaches):
    lines = [LineString([(-110 + i / 100, 39), (-110 + i / 100, 39.01)]) for i in range(len(reaches))]
    return gpd.GeoDataFrame({"id": reaches, "ds": [-1] * len(reaches)}, geometry=lines, crs="EPSG:4326")


@pytest.fixture
def workspace(tmp_path):
    """Reach 2 has no maximum flow."""
    pd.DataFrame({"COMID": [1, 2, 3], "low": [1.0, 1.0, 1.0], "high": [9.0, 0.0, 9.0]}).to_csv(tmp_path / "flows.csv", index=False)
    streams(1, 2, 3).to_parquet(tmp_path / "streams.parquet")
    configs = SimpleNamespace(parallel=False, overwrite=False, raise_errors_if_nothing_in_domain=False,
                              disable_bathymetry=False, representative_cross_section_creation=False,
                              specified_bathyflow_field="low", specified_highflow_field="high",
                              stream_id_field="id", downstream_id_field="ds", move_stream_network_to_thalweg=False)
    files = {name: tmp_path / name for name in ("STRM_File_Clean", "new_stream_raster", "fixed_dem", "VDT_File_Bathy",
                                                "Curve_File_Bathy")}
    return SimpleNamespace(configs=configs, DEM_StrmShp=tmp_path / "streams.parquet",
                           DEM_Reanalsyis_FlowFile=tmp_path / "flows.csv",
                           new_StrmShp_matched=tmp_path / "matched.parquet", **files)


def kept(workspace):
    return gpd.read_parquet(filter_streams_without_reanalysis(workspace))["id"].tolist()


def test_a_stream_without_a_maximum_flow_is_left_out(workspace):
    assert kept(workspace) == [1, 3]


def test_a_second_run_on_files_made_without_the_stream_goes_on(workspace):
    """outlet_exchange's pass2, after minimize_output_files deleted the streams pass1 had left reach 2 out of."""
    workspace.fixed_dem.touch()
    streams(1, 3).to_parquet(workspace.new_StrmShp_matched)
    assert kept(workspace) == [1, 3]


@pytest.mark.parametrize("moved", [(1, 2, 3), None])
def test_files_that_may_hold_the_stream_stop_the_run(workspace, moved):
    workspace.fixed_dem.touch()
    if moved:
        streams(*moved).to_parquet(workspace.new_StrmShp_matched)
    with pytest.raises(ValueError, match="overwrite"):
        filter_streams_without_reanalysis(workspace)


def test_streams_that_are_moved_are_all_kept_until_after_the_move(workspace):
    """The rasters made from every stream don't stop the run then, but moved streams that hold reach 2 do."""
    workspace.configs.move_stream_network_to_thalweg = True
    workspace.fixed_dem.touch()
    assert kept(workspace) == [1, 2, 3]
    streams(1, 2, 3).to_parquet(workspace.new_StrmShp_matched)
    with pytest.raises(ValueError, match="overwrite"):
        filter_streams_without_reanalysis(workspace)


def test_the_moved_network_leaves_out_the_streams_without_usable_flows(workspace):
    moved = streams(1, 2, 3)
    moved["ds"] = [2, 3, -1]
    network, raster = _with_usable_flows(workspace, moved, np.array([[1, 2, 3, 0]], np.int32))
    assert network.set_index("id")["ds"].to_dict() == {1: -1, 3: -1}
    assert raster.tolist() == [[1, 0, 3, 0]]
