"""DeepSeek chat completions, with bounded transport and protocol retries."""
import os
import time

import httpx

from .errors import ProviderError


class ChatClient:
    def __init__(self, settings, *, transport=None, sleep=time.sleep):
        self.settings = settings
        self.transport = transport
        self.sleep = sleep

    def __call__(self, *, messages, tools, tool_choice):
        key = os.environ.get("DEEPSEEK_API_KEY", "")
        if not key:
            raise ProviderError("DEEPSEEK_API_KEY is not set")
        payload = {
            "model": self.settings["model"], "messages": messages, "tools": tools,
            "tool_choice": tool_choice, "temperature": 0,
            "thinking": {"type": "disabled"}, "stream": False,
        }
        attempts = self.settings.get("transport_attempts_per_turn", 8)
        error = "No completion received"
        for attempt in range(attempts):
            try:
                with httpx.Client(transport=self.transport,
                                  timeout=self.settings.get("timeout_s", 180)) as client:
                    response = client.post(
                        self.settings["base_url"].rstrip("/") + "/chat/completions",
                        headers={"Authorization": "Bearer " + key}, json=payload)
                if response.status_code != 200:
                    error = "DeepSeek HTTP " + str(response.status_code)
                    if response.status_code != 429 and response.status_code < 500:
                        raise ProviderError(error)
                else:
                    try:
                        data = response.json()
                    except ValueError:
                        data = None
                    completion = _completion(data)
                    if completion is not None:
                        return completion
                    error = "DeepSeek returned malformed completion JSON"
            except httpx.HTTPError as exc:
                error = "DeepSeek transport error: " + type(exc).__name__
            if attempt + 1 < attempts:
                self.sleep(min(2 ** attempt, 30))
        raise ProviderError(error + f" after {attempts} attempts")


def _completion(data):
    if not isinstance(data, dict):
        return None
    choices = data.get("choices")
    if not isinstance(choices, list) or not choices or not isinstance(choices[0], dict):
        return None
    message = choices[0].get("message")
    if not isinstance(message, dict):
        return None
    calls = message.get("tool_calls") or []
    if not isinstance(calls, list):
        return None
    for call in calls:
        if not isinstance(call, dict) or not isinstance(call.get("function"), dict):
            return None
        function = call["function"]
        if not isinstance(call.get("id"), str) or not isinstance(function.get("name"), str):
            return None
        if not isinstance(function.get("arguments"), (str, dict)):
            return None
    usage = data.get("usage") or {}
    if not isinstance(usage, dict):
        return None
    try:
        usage = {key: int(usage.get(key) or 0) for key in
                 ("prompt_tokens", "completion_tokens", "total_tokens")}
    except (ValueError, TypeError, OverflowError):
        return None
    return {"message": message, "calls": calls, "usage": usage,
            "response_id": data.get("id"), "model": data.get("model"),
            "system_fingerprint": data.get("system_fingerprint"),
            "finish_reason": choices[0].get("finish_reason")}
