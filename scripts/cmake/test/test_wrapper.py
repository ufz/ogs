"""Exercise CTest wrapper logging and output-property handling."""

import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

CMAKE = sys.argv.pop(1)
CTEST = sys.argv.pop(1)
ROOT = Path(sys.argv.pop(1))
WRAPPER = ROOT / "scripts/cmake/test/AddTestWrapper.cmake"


def quote(value):
    return '"' + str(value).replace("\\", "\\\\").replace('"', '\\"') + '"'


class WrapperTest(unittest.TestCase):
    def run_case(self, *modes, regexes=None, will_fail=False, ci=False):
        """Runs the wrapper once per mode in the same directory."""
        regexes = regexes or {}
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            script = path / "child.py"
            script.write_text(
                "import sys, time\n"
                "print('alpha before beta', 'mode', sys.argv[1], flush=True)\n"
                "print('diagnostic stderr', file=sys.stderr, flush=True)\n"
                "if sys.argv[1] == 'timeout': time.sleep(30)\n"
                "if sys.argv[1] == 'large_failure': print('X' * 30000); sys.exit(7)\n"
                "if sys.argv[1] == 'failure': sys.exit(7)\n"
            )
            env = os.environ.copy()
            if ci:
                env["CI"] = "true"
            else:
                env.pop("CI", None)
            for mode in modes:
                proc = self.run_ctest(path, script, mode, regexes, will_fail, env)
            # as_posix keeps keys comparable across platforms (Windows uses
            # backslashes in str(PurePath)).
            logs = {
                f.relative_to(path).as_posix(): f.read_text()
                for f in path.rglob("case.log*")
            }
            return proc.returncode, proc.stdout, logs

    @staticmethod
    def run_ctest(path, script, mode, regexes, will_fail, env):
        args = [
            CMAKE,
            f"-DEXECUTABLE={sys.executable}",
            f"-DEXECUTABLE_ARGS={script};{mode}",
            f"-DWORKING_DIRECTORY={path}",
            "-DLOG_FILE_BASENAME=case.log",
            f"-DLOG_ROOT={path}",
            f"-DTEST_COMMAND_IS_EXPECTED_TO_SUCCEED={'false' if will_fail or 'PASS' in regexes else 'true'}",
        ]
        args.append(f"-DECHO_LOG={'ON' if regexes else 'OFF'}")
        args += ["-P", str(WRAPPER)]
        props = ["TIMEOUT", "5"]
        if will_fail:
            props += ["WILL_FAIL", "TRUE"]
        for kind, expression in regexes.items():
            props += [f"{kind}_REGULAR_EXPRESSION", expression]
        (path / "CTestTestfile.cmake").write_text(
            "add_test(case "
            + " ".join(map(quote, args))
            + ")\n"
            + "set_tests_properties(case PROPERTIES "
            + " ".join(map(quote, props))
            + ")\n"
        )
        return subprocess.run(
            [CTEST, "--output-on-failure"],
            cwd=path,
            env=env,
            capture_output=True,
            text=True,
            timeout=40,
            check=False,
        )

    def test_success_and_ci_log_policy(self):
        code, _, logs = self.run_case("success")
        assert code == 0
        assert "alpha before beta" in logs["case.log"]
        code, _, logs = self.run_case("success", ci=True)
        assert code == 0
        assert logs == {}

    def test_failure_tail_and_expected_failure(self):
        code, output, logs = self.run_case("failure")
        assert code != 0
        assert "diagnostic stderr" in output
        assert "alpha before beta" in logs["case.log"]
        code, _, logs = self.run_case("failure", will_fail=True, ci=True)
        assert code == 0
        assert "command_failed_as_expected/case.log" in logs

    def test_large_failure_is_bounded(self):
        code, output, logs = self.run_case("large_failure")
        assert code != 0
        assert len(logs["case.log"]) > 30000
        assert len(output) < 12000

    def test_timeout_keeps_partial_log(self):
        code, output, logs = self.run_case("timeout")
        assert code != 0
        assert "Timeout" in output
        assert "case.log" in output
        assert "diagnostic stderr" in logs["case.log.part"]

    def test_passing_retry_keeps_failed_log(self):
        code, _, logs = self.run_case("failure", "success", ci=True)
        assert code == 0
        assert "mode failure" in logs["case.log"]

    def test_output_expressions(self):
        code, output, _ = self.run_case("success", regexes={"PASS": "alpha;beta"})
        assert code == 0
        assert "Skipped" not in output
        code, output, _ = self.run_case(
            "success", regexes={"SKIP": "alpha before beta"}
        )
        assert code == 0
        assert "Skipped" in output
        code, output, _ = self.run_case("success", regexes={"PASS": "not present"})
        assert code != 0
        assert "Required regular expression not found" in output
        code, output, _ = self.run_case(
            "success", regexes={"FAIL": "diagnostic stderr"}
        )
        assert code != 0
        assert "Error regular expression found" in output
        # Expected failures (PASS expression, non-zero exit) pass.
        code, _, _ = self.run_case("failure", regexes={"PASS": "diagnostic stderr"})
        assert code == 0


if __name__ == "__main__":
    unittest.main()
