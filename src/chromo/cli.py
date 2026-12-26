"""
A commandline interface that mimics CRMC to ease transition from CRMC.

CRMC (Cosmic Ray Monte Carlo package) https://web.ikp.kit.edu/rulrich/crmc.html
"""

import argparse
import os
from math import sqrt
from pathlib import Path

from particle import Particle
from rich.filesize import decimal
from rich.progress import (
    BarColumn,
    MofNCompleteColumn,
    Progress,
    ProgressColumn,
    Task,
    TaskProgressColumn,
    TimeRemainingColumn,
)
from rich.text import Text

from chromo import __version__ as version
from chromo import models, writer
from chromo.cli_log import write_log
from chromo.constants import GeV, MeV
from chromo.kinematics import CenterOfMass, FixedTarget, Momentum
from chromo.util import AZ2pdg, get_all_models, name2pdg, tolerant_string_match


class SpeedColumn(ProgressColumn):
    """Renders generation speed."""

    def render(self, task: "Task") -> Text:
        """Show generation speed."""
        speed = task.finished_speed or task.speed
        if speed is None:
            return Text("?", style="progress.data.speed")
        return Text(f"{speed:.0f}/s", style="progress.data.speed")


def estimate_final_size(nbytes, n_done, n_total):
    """Estimate the final file size from bytes written so far.

    Scales the current file size by n_total / n_done. Returns None
    if the estimate is not well-defined yet (no events written).
    """
    if n_done <= 0 or n_total <= 0:
        return None
    return nbytes * n_total / n_done


class SizeColumn(ProgressColumn):
    """Renders an estimate of the final output file size."""

    def __init__(self, path):
        self._path = Path(path)
        super().__init__()

    def render(self, task: "Task") -> Text:
        """Show final file size estimate extrapolated from current size."""
        try:
            nbytes = self._path.stat().st_size
        except OSError:
            return Text("?", style="dim")
        estimated = estimate_final_size(nbytes, task.completed, task.total)
        if estimated is None:
            return Text("?", style="dim")
        return Text(f"~{decimal(estimated)}", style="dim")


# Only add numbers here for backward-compatibility with CRMC.
# Chromo-exclusive models do not get a number and should not be added here.
MODELS = {
    0: models.EposLHC,
    # 1: models.Epos199,
    2: models.QGSJet01d,
    # 3: models.Gheisha,
    4: models.Pythia6,
    # 5: models.Hijing138,
    6: models.Sibyll23d,
    7: models.QGSJetII04,
    8: models.Phojet19,
    11: models.QGSJetII03,
    # 12 refers to different DPMJet versions in CRMC
    12: models.DpmjetIII307,
}

VALID_MODELS = []
VALID_MODELS_HELP = []
for M in get_all_models():
    for k, v in MODELS.items():
        if v is M:
            VALID_MODELS.append(f"{M.label} [{k}]")
            VALID_MODELS_HELP.append(f"  {M.label:40s} (CRMC #{k})")
            break
    else:
        VALID_MODELS.append(M.label)
        VALID_MODELS_HELP.append(f"  {M.label}")
VALID_MODELS = ", ".join(sorted(VALID_MODELS))
VALID_MODELS_HELP = "Available models:\n" + "\n".join(sorted(VALID_MODELS_HELP))

FORMATS = {
    "hepmc": writer.Hepmc,
    "hepmc:gz": writer.Hepmc,
    "root": writer.Root,
    "root:vertex": lambda *args: writer.Root(*args, write_vertices=True),
    "svg": writer.Svg,
    "null": writer.Null,
    # "lhe",
    # "lhegz",
}
VALID_FORMATS = f"{', '.join(FORMATS)}"


def extension(format):
    extension, *options = format.split(":")
    if "gz" in options:
        return f"{extension}.gz"
    return extension


class NoWrap(argparse.RawDescriptionHelpFormatter):
    """
    Help formatter that prevents argparse from re-wrapping text
    when the help string contains newline characters.
    """

    def _split_lines(self, text, width):
        # If manual newlines exist, return them literally.
        if "\n" in text:
            return text.splitlines()
        return super()._split_lines(text, width)


def process_particle(x):
    try:
        x = int(x)
        if x > 10000:
            z = x // 10000
            a = (x % 10000) / 10
            return AZ2pdg(a, z)
        return x  # noqa: TRY300
    except ValueError:
        pass

    # handle any special names recognised by CRMC here
    # ...

    try:
        return name2pdg(x)
    except KeyError:
        msg = f"particle name {x} not recognized"
        raise SystemExit(msg)


def parse_arguments():
    parser = argparse.ArgumentParser(
        formatter_class=NoWrap,
        description=(
            "A commandline interface that mimics CRMC to ease transition from CRMC.\n\n"
            "CRMC (Cosmic Ray Monte Carlo package) https://web.ikp.kit.edu/rulrich/crmc.html"
        ),
    )
    parser.add_argument("-v", "--version", action="store_true", help="print version")
    parser.add_argument(
        "-s",
        "--seed",
        type=int,
        default=0,
        help="seed between 1 and 1e9 (default is 0, which generates random seed)",
    )
    parser.add_argument(
        "-n",
        "--number",
        type=int,
        default=1,
        help="number of collisions (default is 1)",
    )
    parser.add_argument(
        "-m",
        "--model",
        default=0,
        help=(
            "Select event generator by name or CRMC number.\n"
            "Names support case-insensitive partial matching (e.g., 'sibyll', 'epos').\n"
            f"{VALID_MODELS_HELP}"
        ),
    )
    parser.add_argument(
        "-p",
        "--projectile-momentum",
        type=float,
        default=0,
        help="projectile momentum in GeV/c",
    )
    parser.add_argument(
        "-P",
        "--target-momentum",
        type=float,
        default=0,
        help="target momentum in GeV/c",
    )
    parser.add_argument("-S", "--sqrts", type=float, default=0, help="sqrt(s) in GeV")
    parser.add_argument(
        "-i",
        "--projectile-id",
        default="p",
        help="PDG ID or particle name (default is proton)",
    )
    parser.add_argument(
        "-I",
        "--target-id",
        default="p",
        help="PDG ID or particle name (default is proton)",
    )
    parser.add_argument(
        "-o",
        "--output",
        default="",
        help=f"output format: {VALID_FORMATS} (default is hepmc)",
    )
    parser.add_argument(
        "-f",
        "--out",
        help="output file name (generated if none provided); "
        "format is guessed from the file extension if --output is not specified",
    )
    parser.add_argument(
        "-c",
        "--config",
        help="configuration file for generator; configuration is Python code which "
        "interacts with the variable `model` that represents the model instance",
    )
    parser.add_argument(
        "--filter",
        metavar="PATH",
        help="Python file defining a function filter(event) -> EventData or None; "
        "called for each generated event, the returned event is written and None "
        "discards the event",
    )
    parser.add_argument("--log-file", help="also write log to this file")
    parser.add_argument(
        "--log-level",
        choices=["brief", "normal", "verbose"],
        default="normal",
        help="log detail level: brief (minimal), normal (changed settings), "
        "verbose (all settings)",
    )

    args = parser.parse_args()

    if args.version:
        print(f"chromo {version}")  # noqa: T201
        raise SystemExit

    if args.seed <= 0:
        args.seed = int.from_bytes(os.urandom(4), "little")

    if args.number <= 0:
        raise SystemExit("Error: number must be positive")

    try:
        model_number = int(args.model)
        Model = MODELS[model_number]
    except KeyError:
        msg = f"Error: model={args.model} is invalid ({VALID_MODELS})"
        raise SystemExit(msg)
    except ValueError:
        # args.model is not a number.
        # Find model that matches string spec.
        matches = []
        x = args.model.lower()
        for M in get_all_models():
            y = M.label.lower()
            # If exact match found, stop search. This rule is necessary to e.g. select
            # Sibyll-2.3, since Sibyll-2.3d would also match otherwise, always leading to
            # ambiguity. The suffix of versions patched in chromo can be left out.
            if x in (y, y.removesuffix("-chromo")):
                Model = M
                break
            if tolerant_string_match(x, y):
                matches.append(M)
        else:
            if len(matches) == 1:
                Model = matches[0]
            elif len(matches) == 0:
                msg = f"Error: model={args.model} has no match ({VALID_MODELS})"
                raise SystemExit(msg)
            else:
                msg = (
                    f"Error: model={args.model} is ambiguous, "
                    f"matches ({', '.join(v.label for v in matches)})"
                )
                raise SystemExit(msg)
    args.model = Model

    args.projectile_id = process_particle(args.projectile_id)
    args.target_id = process_particle(args.target_id)

    args.projectile_momentum *= GeV
    args.target_momentum *= GeV
    args.sqrts *= GeV
    pr = args.projectile_momentum
    ta = args.target_momentum
    if args.sqrts < 0:
        msg = f"Error: sqrt(s) is negative {args.sqrts / GeV} GeV"
        raise SystemExit(msg)
    if (pr != 0 or ta != 0) and args.sqrts != 0:
        raise SystemExit("Error: either set sqrts or momenta, but not both")
    if pr == 0 and ta == 0 and args.sqrts == 0:
        raise SystemExit(
            "Error: you need to specify particle momenta or the CMS energy"
        )

    if pr != 0 or ta != 0:
        # compute sqrt(s)
        m1 = Particle.from_pdgid(args.projectile_id).mass * MeV
        m2 = Particle.from_pdgid(args.target_id).mass * MeV
        e1 = sqrt(m1**2 + pr**2)
        e2 = sqrt(m2**2 + ta**2)
        a = e1 + e2
        b = pr + ta
        s = (a + b) * (a - b)
        if s <= 0:
            raise SystemExit("Error: s <= 0")
        args.sqrts = sqrt(s)

    if args.out == "-":
        args.output = "hepmc"
        raise SystemExit("Error: output to stdout not yet supported")
    if args.out:  # filename was provided
        args.out = Path(args.out)
        suffixes = args.out.suffixes
        if suffixes and suffixes[-1] in [".gz", ".bz2"]:
            format = ":".join(x[1:] for x in args.out.suffixes[-2:])
        else:
            format = suffixes[-1].lstrip(".") if suffixes else ""
        # check if both format and args.output are defined and are different
        if format and args.output and format != args.output:
            msg = f"Error: File extension of {args.out} does not match {args.output}"
            raise SystemExit(msg)
        if not args.output:
            args.output = format or "hepmc"
    else:  # no filename provided
        if not args.output:
            args.output = "hepmc"
        # generate filename like CRMC
        ext = extension(args.output)
        pid1 = args.projectile_id
        pid2 = args.target_id
        en = f"{args.sqrts / GeV:.0f}"
        mn = Model.pyname.lower()
        fn = f"chromo_{mn}_{args.seed}_{int(pid1)}_{int(pid2)}_{en}.{ext}"
        odir = os.environ.get("CRMC_OUT", ".")
        args.out = Path(odir) / fn
        # append extension
        if not args.out.suffixes[-2:]:
            ext = "." + args.output
            if ext.endswith("gz"):
                ext = ext[:-2] + ".gz"
            args.out = Path(args.out).with_suffix(ext)

    if args.output not in FORMATS:
        msg = f"Error: unknown format {args.output} ({VALID_FORMATS})"
        raise SystemExit(msg)

    if not args.log_file:
        args.log_file = args.out.with_suffix(".log")

    configuration = ""
    if args.config:
        fn = Path(args.config)
        if not fn.exists():
            msg = f"Error: configuration file {args.config} does not exist"
            raise SystemExit(msg)

        lines = ["def configure(model):\n"]
        with open(fn) as f:
            lines.extend([f"    {line}" for line in f])
        configuration = "".join(lines)

    return args, configuration


def load_filter(path):
    import importlib.util
    import sys

    fn = Path(path)
    if not fn.exists():
        msg = f"Error: filter file {path} does not exist"
        raise SystemExit(msg)
    spec = importlib.util.spec_from_file_location("chromo_user_filter", fn)
    if spec is None or spec.loader is None:
        msg = f"Error: cannot import filter file {path}"
        raise SystemExit(msg)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    sys.path.insert(0, str(fn.parent))
    try:
        spec.loader.exec_module(module)
    except Exception as e:
        msg = f"Error in filter file {path}:\n{e}"
        raise SystemExit(msg) from e
    if not callable(getattr(module, "filter", None)):
        msg = f"Error: filter file {path} must define a function filter(event)"
        raise SystemExit(msg)
    return module.filter


def main():
    from rich.console import Console
    from rich.panel import Panel

    args, configuration = parse_arguments()
    event_filter = load_filter(args.filter) if args.filter else None

    p1 = Particle.from_pdgid(args.projectile_id)
    p2 = Particle.from_pdgid(args.target_id)
    pr = args.projectile_momentum
    ta = args.target_momentum

    msg = f"""\
  [repr.str]Model[/repr.str]\t\t[bold]{args.model.label}[/bold]
  [repr.str]Projectile[/repr.str]\t[bold]{p1.name}[/bold]\
 ([repr.number]{int(args.projectile_id)}[/repr.number])
  [repr.str]Target[/repr.str]\t[bold]{p2.name}[/bold]\
 ([repr.number]{int(args.target_id)}[/repr.number])\
"""
    if pr != 0 or ta != 0:
        msg += f"""
  [repr.str]Projectile momentum[/repr.str]\t[magenta]{pr:g} GeV/c[/magenta]
  [repr.str]Target momentum[/repr.str]\t[magenta]{ta:g} GeV/c[/magenta]\
"""
    msg += f"""
  [repr.str]sqrt(s)[/repr.str]\t[magenta]{args.sqrts:g} GeV[/magenta]
  [repr.str]Collisions[/repr.str]\t[repr.number]{args.number}[/repr.number]
  [repr.str]Seed[/repr.str]\t\t[repr.number]{args.seed}[/repr.number]
  [repr.str]Format[/repr.str]\t{args.output}\
"""
    if args.config:
        msg += f"\n  [repr.str]Configuration[/repr.str]\t{args.config}"
    if args.filter:
        msg += f"\n  [repr.str]Filter[/repr.str]\t\t{args.filter}"

    console = Console()
    console.print(
        Panel(msg, title=f"[bold]chromo [green]{version}[/green][/bold]", width=78)
    )

    if args.log_file:
        console.print(f"Logging to: {args.log_file}")

    if pr > 0 and ta == 0:  # fixed target mode
        evt_kin = FixedTarget(Momentum(pr), args.projectile_id, args.target_id)
    else:  # cms mode
        evt_kin = CenterOfMass(args.sqrts, args.projectile_id, args.target_id)

    task_id = None
    try:
        model = args.model(evt_kin, seed=args.seed)
        if configuration:
            try:
                d = {}
                exec(configuration, d)
                d["configure"](model)
            except Exception as e:
                msg = f"Error in configuration code:\n\n{configuration}, {e}"
                raise RuntimeError(msg) from e

        ofile = FORMATS[args.output](args.out, model)
        with ofile:
            # workaround: several models generate extra print when first
            # event is generated, this interferes with progress bar so we
            # create bar only after second event is generated
            with Progress(
                MofNCompleteColumn(),
                BarColumn(),
                TaskProgressColumn(),
                "ETA",
                TimeRemainingColumn(elapsed_when_finished=True),
                SpeedColumn(),
                SizeColumn(args.out),
            ) as bar:
                for event in model(args.number):
                    if event_filter is not None:
                        try:
                            event = event_filter(event)
                        except Exception as e:
                            import traceback

                            msg = (
                                f"Error in filter file {args.filter}:\n"
                                f"{traceback.format_exc()}"
                            )
                            raise RuntimeError(msg) from e
                    if event is not None:
                        ofile.write(event)
                    if task_id is None:
                        task_id = bar.add_task("", total=args.number)
                    bar.advance(task_id, 1)

        # Write log file after model has run
        write_log(args, p1, p2, model)
    except Exception:
        if int(os.environ.get("DEBUG", "0")) > 0:
            raise

        import traceback

        msg = traceback.format_exc(chain=False, limit=0)
        raise SystemExit(msg.strip())


if __name__ == "__main__":
    main()
