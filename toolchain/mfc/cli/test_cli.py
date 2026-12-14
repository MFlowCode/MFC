"""
Smoke tests for cli/ modules.

Verifies that modules can be imported and basic functionality works.
"""

import unittest


class TestCliImports(unittest.TestCase):
    """Test that all CLI modules can be imported."""

    def test_schema_import(self):
        """Schema module should import and export expected classes."""
        from . import schema

        self.assertTrue(hasattr(schema, "Command"))
        self.assertTrue(hasattr(schema, "Argument"))
        self.assertTrue(hasattr(schema, "Positional"))
        self.assertTrue(hasattr(schema, "CLISchema"))

    def test_commands_import(self):
        """Commands module should import and have MFC_CLI_SCHEMA."""
        from . import commands

        self.assertTrue(hasattr(commands, "MFC_CLI_SCHEMA"))
        self.assertIsNotNone(commands.MFC_CLI_SCHEMA)

    def test_argparse_gen_import(self):
        """Argparse generator should import."""
        from . import argparse_gen

        self.assertTrue(hasattr(argparse_gen, "generate_parser"))

    def test_completion_gen_import(self):
        """Completion generator should import."""
        from . import completion_gen

        self.assertTrue(hasattr(completion_gen, "generate_bash_completion"))
        self.assertTrue(hasattr(completion_gen, "generate_zsh_completion"))

    def test_docs_gen_import(self):
        """Docs generator should import."""
        from . import docs_gen

        self.assertTrue(hasattr(docs_gen, "generate_cli_reference"))


class TestCliSchema(unittest.TestCase):
    """Test CLI schema structure."""

    def test_cli_schema_has_commands(self):
        """MFC_CLI_SCHEMA should have commands defined."""
        from .commands import MFC_CLI_SCHEMA

        self.assertTrue(len(MFC_CLI_SCHEMA.commands) > 0)

    def test_cli_schema_has_description(self):
        """MFC_CLI_SCHEMA should have a description."""
        from .commands import MFC_CLI_SCHEMA

        self.assertIsNotNone(MFC_CLI_SCHEMA.description)
        self.assertIsInstance(MFC_CLI_SCHEMA.description, str)

    def test_commands_have_names(self):
        """Each command should have a name."""
        from .commands import MFC_CLI_SCHEMA

        for cmd in MFC_CLI_SCHEMA.commands:
            self.assertIsNotNone(cmd.name, "Command missing name")
            self.assertTrue(len(cmd.name) > 0, "Command has empty name")


class TestArgparseGenerator(unittest.TestCase):
    """Test argparse generator."""

    def test_generate_parser_returns_parser(self):
        """generate_parser should return a tuple with ArgumentParser."""
        import argparse

        from .argparse_gen import generate_parser
        from .commands import MFC_CLI_SCHEMA

        result = generate_parser(MFC_CLI_SCHEMA)
        # Returns (parser, subparsers_dict)
        self.assertIsInstance(result, tuple)
        self.assertEqual(len(result), 2)
        parser, subparsers = result
        self.assertIsInstance(parser, argparse.ArgumentParser)
        self.assertIsInstance(subparsers, dict)

    def test_parser_has_subparsers(self):
        """Parser should have subparsers for each command."""
        from .argparse_gen import generate_parser
        from .commands import MFC_CLI_SCHEMA

        parser, subparsers = generate_parser(MFC_CLI_SCHEMA)
        # Should have subparsers for all commands
        self.assertTrue(len(subparsers) > 0)
        # Parser should not raise error when printing help
        try:
            parser.format_help()
        except Exception as e:
            self.fail(f"Parser help failed: {e}")


class TestCompletionGenerator(unittest.TestCase):
    """Test completion script generators."""

    def test_bash_completion_generates_output(self):
        """Bash completion should generate non-empty output."""
        from .commands import MFC_CLI_SCHEMA
        from .completion_gen import generate_bash_completion

        output = generate_bash_completion(MFC_CLI_SCHEMA)
        self.assertIsInstance(output, str)
        self.assertTrue(len(output) > 100)  # Should be substantial
        self.assertIn("complete", output.lower())  # Should contain bash complete

    def test_zsh_completion_generates_output(self):
        """Zsh completion should generate non-empty output."""
        from .commands import MFC_CLI_SCHEMA
        from .completion_gen import generate_zsh_completion

        output = generate_zsh_completion(MFC_CLI_SCHEMA)
        self.assertIsInstance(output, str)
        self.assertTrue(len(output) > 100)
        self.assertIn("compdef", output.lower())  # Should contain zsh compdef


class TestDocsGenerator(unittest.TestCase):
    """Test documentation generator."""

    def test_docs_generates_markdown(self):
        """Docs generator should produce markdown output."""
        from .commands import MFC_CLI_SCHEMA
        from .docs_gen import generate_cli_reference

        output = generate_cli_reference(MFC_CLI_SCHEMA)
        self.assertIsInstance(output, str)
        self.assertTrue(len(output) > 100)
        self.assertIn("#", output)  # Should contain markdown headers


class TestMFCConfigHash(unittest.TestCase):
    """Test MFCConfig __hash__ / __eq__ contract."""

    def test_equal_configs_same_hash(self):
        """Equal MFCConfig objects must have the same hash."""
        from ..state import MFCConfig

        a = MFCConfig()
        b = MFCConfig()
        self.assertEqual(a, b)
        self.assertEqual(hash(a), hash(b))

    def test_different_configs_different_hash(self):
        """Different MFCConfig objects should (likely) have different hashes."""
        from ..state import MFCConfig

        a = MFCConfig(debug=False)
        b = MFCConfig(debug=True)
        self.assertNotEqual(a, b)
        self.assertNotEqual(hash(a), hash(b))

    def test_usable_in_set(self):
        """MFCConfig should be usable in a set."""
        from ..state import MFCConfig

        s = {MFCConfig(), MFCConfig(debug=True)}
        self.assertEqual(len(s), 2)
        self.assertIn(MFCConfig(), s)

    def test_usable_as_dict_key(self):
        """MFCConfig should be usable as a dict key."""
        from ..state import MFCConfig

        d = {MFCConfig(): "default", MFCConfig(debug=True): "debug"}
        self.assertEqual(d[MFCConfig()], "default")


class TestRepeatedListFlags(unittest.TestCase):
    """A repeated nargs="+" flag keeps the last value but must warn (#1875)."""

    def _parse(self, argv):
        from unittest import mock

        from ..state import MFCConfig
        from . import argparse_gen
        from .argparse_gen import SEEN_KEY, generate_parser
        from .commands import MFC_CLI_SCHEMA

        parser, _ = generate_parser(MFC_CLI_SCHEMA, MFCConfig())
        with mock.patch.object(argparse_gen, "cons") as cons:
            ns = vars(parser.parse_args(argv))
        ns.pop(SEEN_KEY, None)
        return ns, cons.print.call_args_list

    def test_repeated_targets_warns(self):
        for argv in (["build", "-t", "pre_process", "-t", "simulation"], ["build", "--targets=pre_process", "--targets", "simulation"], ["build", "-t", "pre_process", "--targets=simulation"]):
            ns, calls = self._parse(argv)
            self.assertEqual(ns["targets"], ["simulation"], argv)
            self.assertEqual(len(calls), 1, argv)
            self.assertIn("more than once", calls[0].args[0])
            self.assertIn("pre_process", calls[0].args[0])

    def test_single_flag_no_warning(self):
        for argv in (["build", "-t", "pre_process", "simulation"], ["build"]):
            ns, calls = self._parse(argv)
            self.assertEqual(calls, [], argv)
            self.assertNotIn("_multi_value_seen", ns)
        self.assertEqual(self._parse(["build", "-t", "pre_process", "simulation"])[0]["targets"], ["pre_process", "simulation"])

    def test_other_list_flags_warn(self):
        _, calls = self._parse(["test", "-o", "a", "-o", "b"])
        self.assertEqual(len(calls), 1)
        _, calls = self._parse(["test", "-g", "1", "-g", "2"])
        self.assertEqual(len(calls), 1)


if __name__ == "__main__":
    unittest.main()
