#!/usr/bin/env python3
"""Refresh a Dryad API bearer token and optionally download a file.

Credentials live OUTSIDE the repository in ~/.config/dryad/credentials.env
(chmod 600) as DRYAD_CLIENT_ID / DRYAD_CLIENT_SECRET. A short-lived token
cache is kept in ~/.cache/dryad/token.json. Tokens last 10 h.

Usage:
  scripts/dryad_api.py token
  scripts/dryad_api.py download FILE_ID OUT_PATH
  scripts/dryad_api.py md5
"""
import hashlib
import json
import os
import sys
import time
import urllib.parse
import urllib.request

CONF = os.path.expanduser("~/.config/dryad/credentials.env")
CACHE = os.path.expanduser("~/.cache/dryad/token.json")
TOKEN_URL = "https://datadryad.org/oauth/token"
API = "https://datadryad.org/api/v2"


def load_conf():
    env = {}
    with open(CONF) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#") or "=" not in line:
                continue
            k, v = line.split("=", 1)
            env[k.strip()] = v.strip().strip("'\"")
    if "DRYAD_CLIENT_ID" not in env or "DRYAD_CLIENT_SECRET" not in env:
        raise SystemExit("missing DRYAD_CLIENT_ID / DRYAD_CLIENT_SECRET in " + CONF)
    return env


def refresh_token():
    env = load_conf()
    data = urllib.parse.urlencode({
        "client_id": env["DRYAD_CLIENT_ID"],
        "client_secret": env["DRYAD_CLIENT_SECRET"],
        "grant_type": "client_credentials",
    }).encode()
    req = urllib.request.Request(
        TOKEN_URL, data=data,
        headers={"Content-Type": "application/x-www-form-urlencoded;charset=UTF-8",
                 "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=30) as r:
        payload = json.loads(r.read().decode())
    payload["obtained_at"] = int(time.time())
    os.makedirs(os.path.dirname(CACHE), exist_ok=True)
    old = os.umask(0o077)
    try:
        with open(CACHE, "w") as fh:
            json.dump(payload, fh)
    finally:
        os.umask(old)
    return payload


def get_token(force=False):
    if not force and os.path.exists(CACHE):
        with open(CACHE) as fh:
            tok = json.load(fh)
        if tok.get("obtained_at", 0) + tok.get("expires_in", 0) > time.time() + 1800:
            return tok["access_token"]
    return refresh_token()["access_token"]


class _StripAuthOnRedirect(urllib.request.HTTPRedirectHandler):
    """Drop the Dryad bearer header when redirected to S3 (presigned URL)."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        new = super().redirect_request(req, fp, code, msg, headers, newurl)
        if new is not None and urllib.parse.urlparse(newurl).netloc != urllib.parse.urlparse(req.full_url).netloc:
            for h in list(new.headers):
                if h.lower() == "authorization":
                    new.remove_header(h)
        return new


_OPENER = urllib.request.build_opener(_StripAuthOnRedirect)


def api_get(path, dest=None):
    tok = get_token()
    req = urllib.request.Request(API + path, headers={
        "Authorization": "Bearer " + tok, "Accept": "application/json"})
    try:
        with _OPENER.open(req, timeout=120) as r:
            if dest:
                with open(dest, "wb") as fh:
                    while True:
                        chunk = r.read(1 << 20)
                        if not chunk:
                            break
                        fh.write(chunk)
                return None
            return r.read()
    except urllib.error.HTTPError as e:
        if e.code == 401:
            tok = get_token(force=True)
            req = urllib.request.Request(API + path, headers={
                "Authorization": "Bearer " + tok, "Accept": "application/json"})
            with _OPENER.open(req, timeout=120) as r:
                if dest:
                    with open(dest, "wb") as fh:
                        fh.write(r.read())
                    return None
                return r.read()
        raise


def main():
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    cmd = sys.argv[1]
    if cmd == "token":
        force = "--force" in sys.argv
        print(get_token(force=force))
    elif cmd == "download":
        if len(sys.argv) != 4:
            raise SystemExit("usage: dryad_api.py download FILE_ID OUT_PATH")
        api_get(f"/files/{sys.argv[2]}/download", dest=sys.argv[3])
        h = hashlib.md5()
        with open(sys.argv[3], "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
        print(f"{sys.argv[3]} md5={h.hexdigest()} bytes={os.path.getsize(sys.argv[3])}")
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
