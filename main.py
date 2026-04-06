import sys

from admixture_tool.gui import launch_gui
from admixture_tool.gui.mock_qpadm import SUBPROCESS_FLAG, main as launch_mock_qpadm


def main() -> int:
    if len(sys.argv) > 1 and sys.argv[1] == SUBPROCESS_FLAG:
        return launch_mock_qpadm()
    return launch_gui()


if __name__ == "__main__":
    raise SystemExit(main())
