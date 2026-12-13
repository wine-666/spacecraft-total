from typing import Any


class OpportunityWindowScheduler:
    def build(
        self,
        operations: dict[str, Any],
        opportunities: list[dict[str, Any]] | None = None,
    ) -> dict[str, Any]:
        schedule = operations["schedule"]
        period = int(operations["assumptions"]["orbit_period_min"])
        definitions = schedule["mode_definitions"]
        default_mode = schedule["default_mode"]
        slots = [default_mode] * period
        locked = [False] * period
        decisions = []
        scheduled_by_mode: dict[str, dict[str, Any]] = {}

        for segment in schedule.get("fixed_segments", []):
            start = int(segment["start_min"])
            duration = int(segment["duration_min"])
            self._reserve(slots, locked, segment["mode"], start, duration, True)
            decisions.append(
                {
                    "mode": segment["mode"],
                    "status": "scheduled_fixed",
                    "start_min": start,
                    "duration_min": duration,
                }
            )
            scheduled_by_mode[segment["mode"]] = decisions[-1]

        requests = sorted(
            opportunities if opportunities is not None else schedule.get("opportunities", []),
            key=lambda item: (-int(item.get("priority", 0)), item["mode"]),
        )
        for request in requests:
            duration = int(request["duration_min"])
            selected = None
            earliest_start = 0
            after_mode = request.get("after_mode")
            if after_mode:
                predecessor = scheduled_by_mode.get(after_mode)
                if predecessor is None:
                    decisions.append(
                        {
                            "mode": request["mode"],
                            "status": "unscheduled",
                            "duration_min": duration,
                            "priority": int(request.get("priority", 0)),
                            "reason": f"missing_predecessor:{after_mode}",
                        }
                    )
                    continue
                earliest_start = int(predecessor["start_min"]) + int(
                    predecessor["duration_min"]
                )
            for window_start, window_end in request["windows"]:
                for start in range(
                    max(int(window_start), earliest_start),
                    int(window_end) - duration + 1,
                ):
                    if all(not locked[index] for index in range(start, start + duration)):
                        selected = start
                        break
                if selected is not None:
                    break
            if selected is None:
                decisions.append(
                    {
                        "mode": request["mode"],
                        "status": "unscheduled",
                        "duration_min": duration,
                        "priority": int(request.get("priority", 0)),
                    }
                )
                continue
            self._reserve(slots, locked, request["mode"], selected, duration, True)
            decisions.append(
                {
                    "mode": request["mode"],
                    "status": "scheduled_opportunity",
                    "start_min": selected,
                    "duration_min": duration,
                    "priority": int(request.get("priority", 0)),
                }
            )
            scheduled_by_mode[request["mode"]] = decisions[-1]

        minimum_tail_duration = int(
            schedule.get("minimum_tail_segment_min", 1)
        )
        tail_start = period - 1
        while tail_start > 0 and slots[tail_start - 1] == slots[-1]:
            tail_start -= 1
        tail_duration = period - tail_start
        if (
            tail_start > 0
            and tail_duration < minimum_tail_duration
            and not any(locked[tail_start:])
        ):
            previous_mode = slots[tail_start - 1]
            replaced_mode = slots[-1]
            for index in range(tail_start, period):
                slots[index] = previous_mode
            decisions.append(
                {
                    "mode": previous_mode,
                    "status": "extended_to_remove_short_orbit_tail",
                    "start_min": tail_start,
                    "duration_min": tail_duration,
                    "replaced_mode": replaced_mode,
                }
            )

        timeline = []
        start = 0
        for index in range(1, period + 1):
            if index == period or slots[index] != slots[start]:
                mode = slots[start]
                timeline.append(
                    {
                        "mode": mode,
                        "start_min": start,
                        "duration_min": index - start,
                        "active_loads": list(definitions[mode]["active_loads"]),
                        **{
                            key: value
                            for key, value in definitions[mode].items()
                            if key not in {"mode", "active_loads"}
                        },
                    }
                )
                start = index
        return {
            "strategy": "opportunity_windows",
            "timeline": timeline,
            "decisions": decisions,
            "unscheduled_count": sum(
                item["status"] == "unscheduled" for item in decisions
            ),
        }

    @staticmethod
    def _reserve(
        slots: list[str],
        locked: list[bool],
        mode: str,
        start: int,
        duration: int,
        lock: bool,
    ) -> None:
        if start < 0 or duration <= 0 or start + duration > len(slots):
            raise ValueError(f"Invalid schedule segment: {mode}@{start}+{duration}")
        if lock and any(locked[index] for index in range(start, start + duration)):
            raise ValueError(f"Overlapping locked schedule segment: {mode}")
        for index in range(start, start + duration):
            slots[index] = mode
            locked[index] = lock
