import json
import os
import re

import click

from LUSAS_classes import FILENAME_REGEX

# directory types
directory = click.Path(
    exists=False, readable=True, file_okay=False, dir_okay=True, resolve_path=True
)
file = click.Path(
    exists=True, readable=True, file_okay=True, dir_okay=False, resolve_path=True
)
# flag types
flag_true = dict(required=False, is_flag=True, flag_value=True, default=None)
flag_false = dict(required=False, is_flag=True, flag_value=False)


@click.command()
@click.option(
    "-ie",
    "--ie-directory",
    prompt="Directory containing IE models to process",
    required=True,
    type=directory,
)
@click.option(
    "-fe",
    "--fe-directory",
    prompt="Directory to store the temporary FE models",
    required=True,
    type=directory,
)
@click.option(
    "-l",
    "--loadcase-directory",
    prompt="Directory containing the loadcases to run on the models",
    required=True,
    type=directory,
)
@click.option(
    "-r",
    "--result-directory",
    prompt="Directory to save generated results",
    required=True,
    type=directory,
)
@click.option(
    "-f",
    "--feature-directory",
    prompt="Directory to save processed features",
    required=True,
    type=directory,
)
@click.option(
    "-p",
    "--parameters-file",
    required=False,
    type=file,
)
@click.option(
    "-log",
    "--log-file",
    required=True,
    type=file,
)
@click.option("--loadcase-name", required=False, type=str, default=None)
@click.option("--feature-groups", required=False, multiple=True, type=str)
@click.option("--save-displacement", "save_displacement", **flag_true)
@click.option("--no-save-displacement", "save_displacement", **flag_false)
@click.option("--save-reaction", "save_reaction", **flag_true)
@click.option("--no-save-reaction", "save_reaction", **flag_false)
@click.option("--save-force-moment-beam", "save_force_moment_beam", **flag_true)
@click.option("--no-save-force-moment-beam", "save_force_moment_beam", **flag_false)
@click.option("--save-force-moment-shell", "save_force_moment_shell", **flag_true)
@click.option("--no-save-force-moment-shell", "save_force_moment_shell", **flag_false)
@click.option("--save-loading", "save_loading", **flag_true)
@click.option("--no-save-loading", "save_loading", **flag_false)
@click.option("--save-modal", "save_modal", **flag_true)
@click.option("--no-save-modal", "save_modal", **flag_false)
def validate(
    ie_directory: str,
    fe_directory: str,
    loadcase_directory: str,
    result_directory: str,
    feature_directory: str,
    parameters_file: str,
    log_file: str,
    loadcase_name: str,
    **options,
):
    # display log location
    print(f"Processing Log: {log_file}")

    # load parameters from JSON file
    parameters = {}
    if parameters_file:
        with open(parameters_file, "r") as fs:
            parameters = json.load(fs)

    # merge options into parameters
    for name, value in options.items():
        if name == "feature_groups" and len(value) > 0:
            parameters["featureGroups"] = value
        elif name.startswith("save_") and value != None:
            parts = name.split("_")
            parameters[
                parts[0] + "".join([p[0].capitalize() + p[1:] for p in parts[1:]])
            ] = value

    # load list of IE models
    filename_re = re.compile(FILENAME_REGEX)
    ie_models = []
    for file in os.listdir(ie_directory):
        if filename_re.fullmatch(file):
            ie_models.append(file)

    # process log file
    timestamp_regex = re.compile(r"^([0-9]{2}/){2}[0-9]{4} ([0-9]{2}:){3}")
    section_switch_text = "loading ie model from "
    header_contents, model_contents, current_model = [], {}, None
    with open(log_file, "r") as fs:
        for line in fs:

            # ignore empty lines
            contents = line.strip()
            if len(contents) == 0:
                continue

            # remove timestamp
            contents = (
                (line[20:] if timestamp_regex.match(line) else line).strip().lower()
            )

            # switch current model
            if contents.startswith(section_switch_text):
                current_model = contents[len(section_switch_text) :]

            # header section
            if current_model == None:
                header_contents.append(contents)

            # model contents
            else:
                if current_model not in model_contents:
                    model_contents[current_model] = []
                model_contents[current_model].append(contents)

    # generate headers checks
    header_checks = [
        ("IE Folder", f"ie: {ie_directory.lower()}"),
        ("FE Folder", f"fe: {fe_directory.lower()}"),
        ("Loadcase Folder", f"loadcase: {loadcase_directory.lower()}"),
        ("Results Folder", f"results: {result_directory.lower()}"),
        ("Features Folder", f"features: {feature_directory.lower()}"),
        ("Number of models", f"found {len(ie_models)} potential ie models to process"),
    ]
    for key in parameters:
        header_checks.append(
            (f"Param: {key}", f"{key.lower()}: {parameters[key]}".lower())
        )

    # perform header checks
    print("\n\033[0mHEADER CHECKS")
    for check in header_checks:
        print(
            f"\033[0m{check[0]} ..."
            f"\033[0;{"32m PASS" if check[1] in header_contents else "31m FAIL"}"
        )

    # calculate save checks
    save_checks = [
        (
            " ".join([name[0].capitalize() + name[1:] for name in save.split(" ")]),
            f"saving {save}",
        )
        for save in [
            value if key in parameters and parameters[key] else None
            for key, value in [
                ("saveDisplacement", "displacement"),
                ("saveReaction", "reaction"),
                ("saveForceMomentBeam", "force moment beam"),
                ("saveForceMomentShell", "force moment shell"),
                ("saveLoading", "loading"),
                ("saveModal", "modal analysis"),
            ]
        ]
        + ["results complete"]
        if save is not None
    ]

    # perform model checks
    print("\n\033[0mMODEL CHECKS")
    model_pass, model_fail = 0, 0
    for model in ie_models:
        # calculate model check lines
        model_name = model[: -len(".json")]
        model_checks = (
            [
                ("Initalised", f"loaded model {model_name}"),
                ("Created", f"finished creating lusas model: {model_name}"),
                (
                    "Loadcase",
                    (
                        "assigned loadcase "
                        f"{loadcase_name if loadcase_name else model_name}.lvb"
                    ),
                ),
            ]
            + save_checks
            + [("Saved", f"saved model {model_name}")]
        )
        print(f"\033[0m{model_name} ... \t", end="")

        error_message = None
        # check for no model content
        if model not in model_contents:
            error_message = "No Contents"
        # check for any system crashes
        elif not all(
            [
                False if content.startswith("FAILED:") else True
                for content in model_contents[model]
            ]
        ):
            error_message = "System Error"
        # check if any tests have failed
        elif not all(
            passed := [check[1] in model_contents[model] for check in model_checks]
        ):
            error_message = ", ".join(
                [
                    model_checks[index][0]
                    for index, value in enumerate(passed)
                    if value is False
                ]
            )

        # display message
        message = None
        if error_message is None:
            message = "32m PASS"
            model_pass += 1
        else:
            message = f"31m FAIL ({error_message})"
            model_fail += 1
        print(f"\033[0;{message}")

    # print summary message
    print(
        f"\033[0mTotal Models: {len(ie_models)} (\033[0;32m{model_pass} PASSED"
        f"\033[0m / \033[0;31m{model_fail} FAILED\033[0m)"
    )


if __name__ == "__main__":
    validate()
