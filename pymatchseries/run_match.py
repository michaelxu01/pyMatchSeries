import hyperspy.api as hs
import os
import sys
import click
from pymatchseries import MatchSeries
import numpy as np

""" Align other signals
python run_match.py --path "1216 DPC 8.00 Mx HAADF-DF4 0001.emd" --size 1024 --match True --discover True --align False --match_signal "HAADF,A-C,B-D"
"""

def matchVelox3(file_path, img_signal, size, config_params=None):
    print('Processing for Velox 3.13.3 file format...')
    import h5py
    f = h5py.File(file_path, 'r')
    for key in f['Data']['Image'].keys():
        image_signal = f['Data']['Image'][key]
        import json
        jstring2 = image_signal['Metadata'][:, 0].tobytes().decode().rstrip('\x00')
        parsed2 = json.loads(jstring2)
        detector_type = parsed2['BinaryResult']['Detector']
        if detector_type == img_signal:
            opened_signal = image_signal['Data'][:]
            opened_signal = np.moveaxis(opened_signal, -1, 0).astype(np.float64)

    data_path = os.path.split(file_path)
    folder = data_path[0]
    file_noext = os.path.splitext(data_path[1])[0]
    signal = hs.signals.Signal2D(opened_signal)

    calculation = MatchSeries(signal, path=f"./{file_noext}")

    num_frames = signal.data.shape[0]
    print(f"Using {num_frames} frames for alignment")
    print(calculation.configuration)
    calculation.configuration["numTemplates"] = num_frames
    calculation = set_mx_default_configs(calculation, size=size)

    # Setting user-supplied configuration parameters in the config_params dictionary
    if config_params is not None:
        # assert(type(config_params) == dict)
        try:
            for (param, value) in config_params.items():
                calculation.configuration[f"{param}"] = value
        except (AttributeError, TypeError):
            raise AssertionError("Input var should be dict or config_params dictionary not formatted correctly")

    set_matchseries_path(matchseries_path=
                         '/Users/michaelxu/Documents/GitHub/match-series/quocGCC/projects/electronMicroscopy')

    print(calculation.path)

    completed = calculation.run()
    print(f"match completed for file at {file_path} using signal {img_signal}")
    return completed

def applyVelox3(path: str, name: str, save_stack: bool=True, stage_override=None):
    import tifffile
    if name is None:
        file_name = os.path.split(path)[1]
        name = os.path.splitext(file_name)[0] + '_HAADF'
        print(f"loading: {name}")
    loaded = MatchSeries.load(name)
    print('Processing for Velox 3.13.3 file format...')
    import h5py
    f = h5py.File(path, 'r')
    df4_ind = 0
    for key in f['Data']['Image'].keys():
        print(key)
        image_signal = f['Data']['Image'][key]
        import json
        jstring2 = image_signal['Metadata'][:, 0].tobytes().decode().rstrip('\x00')
        parsed2 = json.loads(jstring2)
        detector_type = parsed2['BinaryResult']['Detector']
        if detector_type == 'HAADF':
            opened_signal = image_signal['Data'][:]
            opened_signal = np.moveaxis(opened_signal, -1, 0).astype(np.float64)
            ind = 0
        elif detector_type == "DF4":
            opened_signal = image_signal['Data'][:]
            opened_signal = np.moveaxis(opened_signal, -1, 0).astype(np.float64)
            ind = df4_ind
            df4_ind += 1

        signal = hs.signals.Signal2D(opened_signal)

        deformed_images = loaded.get_deformed_images(data=signal, stage_override=stage_override)
        print(deformed_images)
        # deformed_images.data
        # deformed_images.compute()
        # deformed_images.plot()
        average = deformed_images.mean()
        # average.plot()
        average.change_dtype('float32')
        # median = deformed_images.median()
        # median.plot()
        # median.change_dtype('float32')
        # average.data.dtype
        parent_dir = os.path.split(path)[0]

        if os.path.exists(parent_dir):
            filename_head = os.path.join(parent_dir,
                                     name + '_' +detector_type+'_' +str(ind))
            if stage_override is not None:
                filename_head = filename_head + 'stage' + stage_override
            average.save(filename_head + '_average.tif')
            # median.save(filename_head + '_median.tif')

            if save_stack:
                min_contrast = deformed_images.inav[:].data[deformed_images.inav[:].data != 0].min()
                deformed_stack = np.dstack(deformed_images.inav[:].data - min_contrast)
                deformed_stack = np.rollaxis(deformed_stack, -1)
                tifffile.imwrite(filename_head + '_stack.tif', deformed_stack, photometric='minisblack')


def open_file(path):
    try:
        signal_cube = hs.load(path, sum_frames=False, lazy=False, load_SI_image_stack=False)
    except:
        raise FileNotFoundError('error opening file')
    return signal_cube


def grab_signal(signal_cube, signal):
    title_list = []
    try:
        for i, data in enumerate(signal_cube[:]):
            i_title = data.metadata.General.title
            if i_title == signal:
                title_list.append(i_title)
                print('Using ', i_title)
                return data
    except:
        return signal_cube
    raise ValueError(
        f"img_signal not formatted correctly or does not exist in file with {title_list} available signals"
    )


def set_mx_default_configs(calculation, size=1024):
    if size==1024:
        calculation.configuration["useCorrelationToInitTranslation"] = 1
        calculation.configuration["numExtraStages"] = 1
        calculation.configuration["startLevel"] = 8  # start at 8 for 1024
        calculation.configuration["precisionLevel"] = 10  # 10=1024, 11=2048
        calculation.configuration["refineStartLevel"] = 9  # start at 9 for 1024
        calculation.configuration["refineStopLevel"] = 10  # 10=1024, 11=2048
    elif size==512:
        calculation.configuration["useCorrelationToInitTranslation"] = 0
        calculation.configuration["numExtraStages"] = 1
        calculation.configuration["startLevel"] = 8  # start at 8 for 1024
        calculation.configuration["precisionLevel"] = 9  # 10=1024, 11=2048
        calculation.configuration["refineStartLevel"] = 8  # start at 9 for 1024
        calculation.configuration["refineStopLevel"] = 9  # 10=1024, 11=2048
    elif size==2048:
        calculation.configuration["useCorrelationToInitTranslation"] = 1
        calculation.configuration["numExtraStages"] = 1
        calculation.configuration["startLevel"] = 10  # start at 8 for 1024
        calculation.configuration["precisionLevel"] = 11  # 10=1024, 11=2048
        calculation.configuration["refineStartLevel"] = 10  # start at 9 for 1024
        calculation.configuration["refineStopLevel"] = 11  # 10=1024, 11=2048
    calculation.configuration["lambda"] = 200
    calculation.configuration["preSmoothSigma"] = 0
    # calculation.configuration["useCorrelationToInitTranslation"] = 1 # for drifty BZT
    # calculation.configuration["numExtraStages"] = 1 # for drifty BZT

    calculation.configuration["templateSkipNums"] = [
        # 0,
        # 1,
        # 2,
        # 3,
        # 4,
        # 5,
        # 6,
        # 7,
        # 8,
        # 9,
        # 10,
        # 11,
        # 12,
        # 13,
        # 14,
        # 15,
        # 16,
        # 17,
        # 18,
        # 19
    ]
    # 1229 6, 7, 8, 9, 10
    # 1231 14, 15, 16, 17, 18
    calculation.configuration['lambdaFactor'] = 5
    # calculation.configuration["templateNumOffset"] = 3
    # calculation.configuration["dontAccumulateDeformation"] = 1
    # calculation.configuration["saveNamedDeformedTemplates"] = 1
    # calculation.configuration["saveNamedDeformedTemplatesExtendedWithMean"] = 1
    return calculation


def set_matchseries_path(matchseries_path):
    curpath = os.environ.get('PATH')
    if matchseries_path in curpath:
        pass
    else:
        os.environ["PATH"] += os.pathsep + matchseries_path
    # os.environ.get('PATH')


def match_series(path, img_signal, size, config_params=None):
    data = open_file(path)
    data_path = os.path.split(path)
    folder = data_path[0]
    file_noext = os.path.splitext(data_path[1])[0]
    signal = grab_signal(signal_cube=data, signal=img_signal)

    calculation = MatchSeries(signal)

    num_frames = signal.data.shape[0]
    size = signal.data.shape[1]
    print(f"Using {num_frames} frames for alignment")
    print(calculation.configuration)
    calculation.configuration["numTemplates"] = num_frames
    calculation = set_mx_default_configs(calculation, size=size)

    # Setting user-supplied configuration parameters in the config_params dictionary
    if config_params is not None:
        # assert(type(config_params) == dict)
        try:
            for (param, value) in config_params.items():
                calculation.configuration[f"{param}"] = value
        except (AttributeError, TypeError):
            raise AssertionError("Input var should be dict or config_params dictionary not formatted correctly")


    set_matchseries_path(matchseries_path=
                         '/Users/michaelxu/Documents/GitHub/match-series/quocGCC/projects/electronMicroscopy')

    print(calculation.path)

    completed = calculation.run()
    print(f"match completed for file at {path} using signal {img_signal}")
    return completed


def discover_matches():
    MatchSeries.discover()

from typing import Union
def apply_match(path: str, name: Union[str, None], signal_to_correct: str, save_stack: bool=True, stage_override=None):
    import tifffile
    import numpy as np
    if name is None:
        file_name = os.path.split(path)[1]
        name = os.path.splitext(file_name)[0] + '_HAADF'
        print(f"loading: {name}")
    loaded = MatchSeries.load(name)
    data = open_file(path)
    # for signal in signal_to_correct:
    signal = grab_signal(signal_cube=data, signal=signal_to_correct)
    deformed_images = loaded.get_deformed_images(data=signal, stage_override=stage_override)
    print(deformed_images)
    # deformed_images.data
    # deformed_images.compute()
    deformed_images.plot()
    average = deformed_images.mean()
    average.plot()
    average.change_dtype('float32')
    # median = deformed_images.median()
    # median.plot()
    # median.change_dtype('float32')
    # average.data.dtype
    parent_dir = os.path.split(path)[0]
    print(parent_dir)
    if os.path.exists(parent_dir):
        filename_head = os.path.join(parent_dir,
                                 os.path.splitext(average.metadata.General.original_filename)[0] + '_' +average.metadata.General.title)
        if stage_override is not None:
            filename_head = filename_head + 'stage' + stage_override
        average.save(filename_head + '_average.tif')
        # median.save(filename_head + '_median.tif')
        print('saved img')
        if save_stack:

            min_contrast = deformed_images.inav[:].data[deformed_images.inav[:].data != 0].min()
            deformed_stack = np.dstack(deformed_images.inav[:].data - min_contrast)
            deformed_stack = np.rollaxis(deformed_stack, -1)
            tifffile.imwrite(filename_head + '_stack.tif', deformed_stack, photometric='minisblack')
            print('saved stack')

from typing import Optional
@click.command()
@click.option("--path", required=False, type=click.Path(exists=True))
@click.option("--size", required=False, type=int)
@click.option("--match", required=True, default=False)
@click.option("--discover", required=True, default=False)
@click.option("--align", required=True, default=False)
@click.option("--match_signal", required=False, type=str)
@click.option("--velox3", required=True, default=False)
@click.option("--name", required=False, default=None)
@click.option("--align_signals", required=False, type=str)
@click.option("--stage_override", default=None)
@click.pass_context
def main(ctx: click.Context, path: str, size:int, match: bool, discover:bool, align: bool, match_signal: Optional[str], velox3: bool, name: Optional[str], align_signals, stage_override):
    if match:
        if velox3:
            matchVelox3(file_path=path, img_signal=match_signal, size=size)
        else:
            match_series(path=path, img_signal=match_signal, size=size)
    elif align:
        if velox3:
            applyVelox3(path=path, name=name, stage_override=stage_override)
        else:
            align_signals_tuple = align_signals.split(sep=',')
            for signal in align_signals_tuple:
                apply_match(path=path, name=name, signal_to_correct=signal, stage_override=stage_override)
    elif discover:
        discover_matches()
    else:
        raise ValueError("Neither match nor align (or signals to match/align) are specified to be performed")


if __name__ == '__main__':
    main()
