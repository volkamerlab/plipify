#!/usr/bin/env bash
# Start JupyterLab on this machine's Tailscale address and print the URLs to open
# from another computer on the same tailnet. Run it through pixi: `pixi run lab-remote`.
# Optional: PORT=9000 pixi run lab-remote
set -euo pipefail

PORT="${PORT:-8888}"

if ! command -v tailscale >/dev/null 2>&1; then
  echo "error: tailscale is not installed on this machine" >&2
  exit 1
fi

TS_IP="$(tailscale ip -4 2>/dev/null | head -n1 || true)"
if [[ -z "$TS_IP" ]]; then
  echo "error: no Tailscale IPv4 address; is tailscale up? (try: tailscale status)" >&2
  exit 1
fi

# MagicDNS name, e.g. box.tail1234.ts.net (trailing dot removed); empty if MagicDNS is off.
TS_NAME="$(tailscale status --json 2>/dev/null \
  | python -c 'import json,sys; print(json.load(sys.stdin)["Self"].get("DNSName","").rstrip("."))' 2>/dev/null || true)"

if ! python -c 'import socket,sys; s=socket.socket(); s.bind((sys.argv[1], int(sys.argv[2])))' "$TS_IP" "$PORT" 2>/dev/null; then
  echo "error: port ${PORT} is already in use; pick another, e.g. PORT=8890 pixi run lab-remote" >&2
  exit 1
fi

TOKEN="$(python -c 'import secrets; print(secrets.token_hex(24))')"

echo
echo "JupyterLab is listening on the Tailscale interface only (${TS_IP}:${PORT})."
echo "Open one of these on your remote computer:"
echo
echo "  http://${TS_IP}:${PORT}/lab?token=${TOKEN}"
if [[ -n "$TS_NAME" ]]; then
  echo "  http://${TS_NAME}:${PORT}/lab?token=${TOKEN}"
fi
echo
echo "Stop it with Ctrl+C."
echo

# port_retries=0: fail rather than silently move to another port, so the URL above stays right.
exec jupyter lab \
  --no-browser \
  --ServerApp.ip="$TS_IP" \
  --ServerApp.port="$PORT" \
  --ServerApp.port_retries=0 \
  --ServerApp.allow_remote_access=True \
  --IdentityProvider.token="$TOKEN"
