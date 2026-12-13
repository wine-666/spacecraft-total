import argparse
import json
import subprocess
import sys
from pathlib import Path
from typing import Sequence


ROOT = Path(__file__).resolve().parents[1]

COMMANDS: dict[str, tuple[str, tuple[str, ...], str]] = {
    "design-profile": (
        "main.py",
        ("profile",),
        "Run a registered mission profile.",
    ),
    "design-requirements": (
        "main.py",
        ("requirements",),
        "Compile user requirements and run a generic design.",
    ),
    "design-interactive": (
        "main.py",
        ("requirements",),
        "Run requirements from text, a request file, or an interactive prompt.",
    ),
    "design-agent": (
        "main.py",
        ("agent",),
        "Run the configured LLM coordinator.",
    ),
    "mission-lunar-12u": (
        "scripts/missions/run_lunar_12u_stage_test.py",
        (),
        "Run the lunar 12U reference mission.",
    ),
    "mission-psyche-overall": (
        "scripts/missions/run_psyche_overall.py",
        (),
        "Build the Psyche sampling spacecraft concept baseline.",
    ),
    "mission-psyche-timeline": (
        "scripts/missions/run_psyche_timeline.py",
        (),
        "Replay the Psyche mission and validate phase handoffs.",
    ),
    "mission-psyche-modal": (
        "scripts/missions/run_psyche_modal.py",
        (),
        "Rebuild the Psyche internal assembly and solve the deployed modal study with CalculiX.",
    ),
    "mission-psyche-launch-modes": (
        "scripts/missions/run_psyche_launch_modes.py",
        (),
        "Solve stowed Psyche frame and local folded wing modes with CalculiX.",
    ),
    "mission-large-eo": (
        "scripts/missions/run_large_earth_observation_stage_test.py",
        (),
        "Run the large Earth-observation reference mission.",
    ),
    "mission-product-benchmark": (
        "scripts/missions/run_verified_product_integration_benchmark.py",
        (),
        "Run the verified-product integration benchmark.",
    ),
    "report-lunar-12u": (
        "scripts/missions/generate_lunar_12u_report.py",
        (),
        "Generate the lunar 12U report.",
    ),
    "report-large-eo": (
        "scripts/missions/generate_large_earth_observation_report.py",
        (),
        "Generate the large Earth-observation report.",
    ),
    "evidence-large-eo": (
        "scripts/missions/collect_large_eo_stage_evidence.py",
        (),
        "Collect large Earth-observation stage evidence.",
    ),
    "validate-tests": (
        "scripts/validation/run_tests.py",
        (),
        "Run quick, core, or full deterministic regressions.",
    ),
    "validate-encoding": (
        "scripts/validation/check_text_encoding.py",
        (),
        "Run the UTF-8 and internal-language boundary gate.",
    ),
    "validate-architecture": (
        "spacecraft_design/validation/architecture_dependencies.py",
        (),
        "Audit package dependency direction.",
    ),
    "validate-product-evidence": (
        "scripts/validation/compare_product_evidence_with_model.py",
        (),
        "Compare product evidence with the engineering model.",
    ),
    "review-design": (
        "scripts/validation/review_design_with_model.py",
        (),
        "Run advisory LLM self-evaluation on an existing design state.",
    ),
    "validate-acceptance": (
        "scripts/validation/run_project_final_acceptance.py",
        (),
        "Run project convergence acceptance.",
    ),
    "validate-self-reviews": (
        "scripts/validation/audit_self_evaluation_coverage.py",
        (),
        "Audit LLM self-evaluation coverage for formal release missions.",
    ),
    "release-dual-track": (
        "scripts/release/generate_dual_track_baseline.py",
        (),
        "Generate dual-track baseline artifacts.",
    ),
    "release-matrix": (
        "scripts/release/run_cross_family_release_matrix.py",
        (),
        "Run the cross-family release matrix.",
    ),
    "release-package": (
        "scripts/release/generate_convergence_release.py",
        (),
        "Generate or explicitly rebaseline the convergence package.",
    ),
    "release-audit": (
        "scripts/release/audit_post_freeze_changes.py",
        (),
        "Audit frozen-interface drift.",
    ),
    "release-closure-plan": (
        "scripts/release/generate_task_capability_closure_plan.py",
        (),
        "Generate task capability closure actions.",
    ),
    "release-sandbox": (
        "scripts/release/build_sandbox_distribution.py",
        (),
        "Build secret-free core and optional knowledge distribution archives.",
    ),
    "maintenance-training-export": (
        "scripts/maintenance/export_training_samples.py",
        (),
        "Export training samples.",
    ),
    "maintenance-budget-export": (
        "scripts/maintenance/export_budget_tables.py",
        (),
        "Export engineering budget tables.",
    ),
    "maintenance-knowledge-promote": (
        "scripts/maintenance/promote_knowledge_staging.py",
        (),
        "Promote validated knowledge staging artifacts.",
    ),
    "maintenance-markdown-export": (
        "scripts/maintenance/export_markdown_report.py",
        (),
        "Export a Markdown report.",
    ),
    "maintenance-sanitize-evidence": (
        "scripts/maintenance/sanitize_web_evidence.py",
        (),
        "Sanitize collected web evidence.",
    ),
    "sandbox-init": (
        "scripts/maintenance/sandbox_environment.py",
        ("init",),
        "Create missing sandbox templates without overwriting user files.",
    ),
    "sandbox-validate": (
        "scripts/maintenance/sandbox_environment.py",
        ("validate",),
        "Validate local runtime and provider configuration without network calls.",
    ),
    "sandbox-acceptance": (
        "scripts/validation/validate_sandbox_delivery.py",
        (),
        "Verify offline new-user handover readiness without reading credentials.",
    ),
    "sandbox-design": (
        "scripts/design/guided_design.py",
        (),
        "Run a recoverable guided design, trade, review, and delivery session.",
    ),
}


def command_argv(command: str, arguments: Sequence[str]) -> list[str]:
    relative_path, prefix, _ = COMMANDS[command]
    target = ROOT / relative_path
    if not target.is_file():
        raise FileNotFoundError(f"CLI target is missing: {target}")
    return [sys.executable, str(target), *prefix, *arguments]


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Unified operator entry point for design, validation, and release commands."
    )
    parser.add_argument("--list", action="store_true", help="List stable command names.")
    parser.add_argument(
        "--show-command",
        action="store_true",
        help="Print the resolved command without executing it.",
    )
    parser.add_argument("command", nargs="?", choices=sorted(COMMANDS))
    parser.add_argument("arguments", nargs=argparse.REMAINDER)
    args = parser.parse_args(argv)
    setattr(args, "parser", parser)
    return args


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    if args.list:
        print(
            json.dumps(
                {
                    name: definition[2]
                    for name, definition in sorted(COMMANDS.items())
                },
                indent=2,
            )
        )
        return 0
    if args.command is None:
        args.parser.print_help()
        return 0
    resolved = command_argv(args.command, args.arguments)
    if args.show_command:
        print(json.dumps(resolved, indent=2))
        return 0
    return subprocess.run(resolved, cwd=ROOT, check=False).returncode


if __name__ == "__main__":
    raise SystemExit(main())
