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


@pytest.mark.parametrize('resource_type', ['filepaths', 'data'])
@pytest.mark.parametrize('dtypes', ['well_data_dtypes', 'metadata_dtypes', 'xyz_dtypes'])
def test_define_dtypes(resource_type, dtypes):
    """Datatypes can be a file or a dict, and may include columns that are not in the data"""
    well_data = pd.read_csv(w4h.get_resources()['well_data'], low_memory=False)
    datatypes = w4h.get_resources(resource_type)[dtypes]

    result = w4h.define_dtypes(well_data, datatypes)

    assert list(result.columns) == list(well_data.columns)
    assert result['LATITUDE'].dtype == ('float64' if dtypes == 'well_data_dtypes' else 'float32')
    # API numbers do not fit into 32 bits
    assert (result['API_NUMBER'] == well_data['API_NUMBER']).all()


if __name__ == "__main__":
    test_run()
