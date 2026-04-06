from __future__ import annotations

import sys

from PySide6.QtWidgets import QApplication

from admixture_tool.gui.logging_setup import configure_gui_logging, gui_logger
from admixture_tool.gui.main_window import AdmixtureMainWindow


def launch_gui() -> int:
    log_file = configure_gui_logging()
    gui_logger().info("Starting AdmixtureToolV1 GUI")
    app = QApplication(sys.argv)
    window = AdmixtureMainWindow()
    window.set_log_file(log_file)
    window.show()
    return app.exec()
