from __future__ import annotations

import logging
import sys

import pytest

from vulcan.logs import setup_logger

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]


def test_setup_logger_rejects_invalid_level(tmp_path):
    with pytest.raises(ValueError, match='Invalid log level'):
        setup_logger(logpath=str(tmp_path / 'vulcan.log'), level='verbose', logterm=False)


def test_setup_logger_writes_to_file(tmp_path):
    logpath = tmp_path / 'vulcan.log'
    logger = setup_logger(logpath=str(logpath), level='INFO', logterm=False)

    logger.info('hello from test')

    assert logpath.exists()
    assert 'hello from test' in logpath.read_text()


@pytest.fixture
def log(tmp_path, monkeypatch):
    """Path of a log file; the logger and the exception hook are as before after the test."""
    logger = logging.getLogger('fwl')
    handlers, level = logger.handlers[:], logger.level
    monkeypatch.setattr(sys, 'excepthook', sys.excepthook)
    yield tmp_path / 'vulcan.log'
    for handler in logger.handlers:
        handler.close()
    logger.handlers[:] = handlers
    logger.setLevel(level)


def test_a_new_run_starts_a_new_log(log, capsys):
    """The file holds the messages of the last run only, and each message comes once."""
    for run in ('first', 'second'):
        setup_logger(logpath=str(log), level='warning').warning(f'{run} run')
        logging.getLogger('fwl').info('below the level')
    assert log.read_text() == '[ WARNING ] second run\n'
    lines = capsys.readouterr().out.splitlines()
    assert len(lines) == 2
    assert lines[1].endswith('second run') and '\x1b[' in lines[1]  # coloured in the terminal


def test_an_error_that_stops_the_run_is_in_the_log(log, capsys):
    """The traceback goes to the log. An interrupt by the user goes to the terminal as usual."""
    setup_logger(logpath=str(log), logterm=False)
    for error in (ValueError('no steady state'), KeyboardInterrupt()):
        try:
            raise error
        except BaseException:
            sys.excepthook(*sys.exc_info())
    text = log.read_text()
    assert '[ CRITICAL ] Uncaught exception' in text and 'ValueError: no steady state' in text
    assert text.endswith('[ ERROR ] KeyboardInterrupt\n')
    terminal = capsys.readouterr().err
    assert 'KeyboardInterrupt' in terminal and 'no steady state' not in terminal
