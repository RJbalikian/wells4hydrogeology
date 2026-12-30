"""
Test basic functionality before commits, deployments, etc.

Runs w4h.run() on local sample data.
"""
import pandas as pd
import pytest

import w4h


def test_run():
    """"Test basic functionality"""
    try:
        resource_dict = w4h.get_resources()

        w4h.run(well_data=resource_dict['well_data'],
                model_grid=resource_dict['model_grid'],
                surf_elev_grid=resource_dict['surf_elev'],
                bedrock_elev_grid=resource_dict['bedrock_elev'],
                lith_dict=resource_dict['LithologyDict_Exact'],
                target_dict=resource_dict['LithInterps_FineCoarse'],
                study_area=resource_dict['study_area'],
                verbose=True)

        test_passed = True
    except Exception as e:
        print('ERROR:', e)
        test_passed = False

    assert test_passed


def run_sample(**kwargs):
    """Run w4h.run() on local sample data and return the resulting dataset"""
    resource_dict = w4h.get_resources()
    return w4h.run(model_grid=resource_dict['model_grid'],
                   surf_elev_grid=resource_dict['surf_elev'],
                   bedrock_elev_grid=resource_dict['bedrock_elev'],
                   lith_dict=resource_dict['LithologyDict_Exact'],
                   target_dict=resource_dict['LithInterps_FineCoarse'],
                   study_area=resource_dict['study_area'],
                   **kwargs)[1]


@pytest.fixture(scope='module')
def expected():
    """Result of w4h.run() with a filepath"""
    return run_sample(well_data=w4h.get_resources()['well_data'])


@pytest.fixture
def well_data():
    """Sample well data as a dataframe"""
    return pd.read_csv(w4h.get_resources()['well_data'], low_memory=False)


def test_run_dataframe(expected, well_data):
    """A dataframe gives the same result as the file it was read from, and is not modified"""
    original = well_data.copy()
    assert run_sample(well_data=well_data).equals(expected)
    pd.testing.assert_frame_equal(well_data, original)


@pytest.mark.parametrize('crs', ['EPSG:4269', 'EPSG:5070'])
def test_run_geodataframe(expected, crs):
    """A geodataframe gives the same result, whatever its CRS is"""
    gdf = w4h.get_resources('data')['well_data']
    assert run_sample(well_data=gdf.to_crs(crs)).equals(expected)


@pytest.mark.parametrize('as_file', [True, False])
def test_run_metadata(expected, well_data, tmp_path, as_file):
    """Data and metadata can be separate, and may have more columns in common than the well ID"""
    location_cols = ['LATITUDE', 'LONGITUDE', 'ELEVATION']
    metadata = well_data[['API_NUMBER', 'TABLE_NAME'] + location_cols].drop_duplicates('API_NUMBER')
    data = well_data.drop(columns=location_cols + ['geometry'])
    if as_file:
        data.to_csv(tmp_path / 'data.csv', index=False)
        metadata.to_csv(tmp_path / 'metadata.csv', index=False)
        data, metadata = tmp_path / 'data.csv', tmp_path / 'metadata.csv'

    assert run_sample(well_data=data, metadata=metadata).equals(expected)


@pytest.mark.parametrize('crs', [None, 'EPSG:4269', 'EPSG:5070'])
def test_run_metadata_coordinates(expected, well_data, crs):
    """Coordinates from the metadata are used, even if the well data has coordinates or a geometry"""
    metadata = well_data[['API_NUMBER', 'LATITUDE', 'LONGITUDE']].drop_duplicates('API_NUMBER')
    data = well_data.drop(columns='geometry')
    data.loc[::2, ['LATITUDE', 'LONGITUDE']] = None
    if crs is not None:
        data = w4h.get_resources('data')['well_data']
        data['geometry'] = data.translate(xoff=0.05)
        data = data.to_crs(crs)

    assert run_sample(well_data=data, metadata=metadata).equals(expected)


def test_read_xyz_datatypes(tmp_path):
    """User-defined datatypes are used"""
    xyz_file = tmp_path / 'xyz.csv'
    xyz_file.write_text('ID,API_NUMBER,LATITUDE,LONGITUDE,ELEV_FT\n0,121633045100,38.5,-90.2,396.5\n')

    xyz = w4h.read_xyz(xyz_file, datatypes={'API_NUMBER': str, 'ELEV_FT': 'float32'})

    assert xyz['API_NUMBER'].tolist() == ['121633045100']
    assert xyz['ELEV_FT'].dtype == 'float32'


if __name__ == "__main__":
    test_run()
