from __future__ import annotations

import logging
import sys

import pytest

from vulcan.logs import setup_logger

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]


@pytest.fixture(autouse=True)
def as_before(monkeypatch):
    """The logger and the exception hook are as before after each test."""
    logger = logging.getLogger('fwl')
    handlers, level = logger.handlers[:], logger.level
    monkeypatch.setattr(sys, 'excepthook', sys.excepthook)
    yield
    for handler in logger.handlers:
        if handler not in handlers:
            handler.close()
    logger.handlers[:] = handlers
    logger.setLevel(level)


def test_setup_logger_rejects_invalid_level(tmp_path):
    with pytest.raises(ValueError, match='Invalid log level'):
        setup_logger(logpath=str(tmp_path / 'vulcan.log'), level='verbose', logterm=False)


def test_setup_logger_writes_to_file(tmp_path):
    logpath = tmp_path / 'vulcan.log'
    logger = setup_logger(logpath=str(logpath), level='INFO', logterm=False)

    logger.info('hello from test')

    assert logpath.exists()
    assert 'hello from test' in logpath.read_text()


def test_a_new_run_starts_a_new_log(tmp_path, capsys):
    """The file holds the messages of the last run only, and each message comes once."""
    logpath = tmp_path / 'vulcan.log'
    for run in ('first', 'second'):
        setup_logger(logpath=str(logpath), level='warning').warning(f'{run} run')
        logging.getLogger('fwl').info('below the level')
    assert logpath.read_text() == '[ WARNING ] second run\n'
    lines = capsys.readouterr().out.splitlines()
    assert len(lines) == 2
    assert lines[1].endswith('second run') and '\x1b[' in lines[1]  # coloured in the terminal


def test_an_error_that_stops_the_run_is_in_the_log(tmp_path, capsys):
    """The traceback goes to the log. An interrupt by the user goes to the terminal as usual."""
    logpath = tmp_path / 'vulcan.log'
    setup_logger(logpath=str(logpath), logterm=False)
    for error in (ValueError('no steady state'), KeyboardInterrupt()):
        try:
            raise error
        except BaseException:
            sys.excepthook(*sys.exc_info())
    text = logpath.read_text()
    assert '[ CRITICAL ] Uncaught exception' in text and 'ValueError: no steady state' in text
    assert text.endswith('[ ERROR ] KeyboardInterrupt\n')
    terminal = capsys.readouterr().err
    assert 'KeyboardInterrupt' in terminal and 'no steady state' not in terminal
