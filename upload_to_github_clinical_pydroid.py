TOKEN = "PEGA_TU_TOKEN_AQUI"
#!/usr/bin/env python3
"""
Subida automatica del repositorio Clinical Local Packing v2.0
a GitHub desde Pydroid 3 o Colab (sin git CLI).
Uso:
  1) Reemplaza PEGA_TU_TOKEN_AQUI en la linea 1 por tu Personal Access Token (permiso 'repo').
  2) Coloca este script junto a Pirolo2026_Clinical_Local_Packing_v2.0_Zenodo_Package.zip.
  3) Ejecuta este script en Pydroid 3 o Colab.
"""
import base64, json, os, zipfile, urllib.request, urllib.error

REPO_NAME = "clinical-local-packing-audit"
REPO_DESC = "Frozen Local Side-Chain Packing vs ESM-2 650M and AlphaMissense Across 27 Curated Human Disease Genes (21,874 ClinVar Variants)"
ZIP_PATH  = "Pirolo2026_Clinical_Local_Packing_v2.0_Zenodo_Package.zip"

def gh_req(method, url, token, payload=None):
    data = json.dumps(payload).encode("utf-8") if payload is not None else None
    req = urllib.request.Request(
        url, data=data, method=method,
        headers={
            "Authorization": f"token {token}",
            "Accept": "application/vnd.github+json",
            "User-Agent": "Pydroid-GitHub-Uploader",
            "Content-Type": "application/json",
        },
    )
    with urllib.request.urlopen(req, timeout=30) as resp:
        return json.loads(resp.read().decode("utf-8"))

def main():
    token = TOKEN.strip()
    assert token and token != "PEGA_TU_TOKEN_AQUI", "Pega tu GitHub token en la linea 1 antes de correr."
    user = gh_req("GET", "https://api.github.com/user", token)["login"]
    print(f"Autenticado como: {user}")

    try:
        gh_req("POST", "https://api.github.com/user/repos", token, {
            "name": REPO_NAME, "description": REPO_DESC, "private": False
        })
        print(f"Repositorio creado: https://github.com/{user}/{REPO_NAME}")
    except urllib.error.HTTPError as e:
        if e.code == 422:
            print(f"El repositorio {REPO_NAME} ya existe; actualizando archivos...")
        else:
            raise

    assert os.path.exists(ZIP_PATH), f"No se encontro {ZIP_PATH} en {os.getcwd()}"
    with zipfile.ZipFile(ZIP_PATH, "r") as zf:
        for name in zf.namelist():
            if name.endswith("/"):
                continue
            raw = zf.read(name)
            b64 = base64.b64encode(raw).decode("ascii")
            url = f"https://api.github.com/repos/{user}/{REPO_NAME}/contents/{name}"
            payload = {"message": f"Add {name} (v2.0)", "content": b64}
            try:
                existing = gh_req("GET", url, token)
                payload["sha"] = existing["sha"]
            except urllib.error.HTTPError:
                pass
            gh_req("PUT", url, token, payload)
            print(f"  [OK] {name}")

    print(f"\nListo! Repo publicado en: https://github.com/{user}/{REPO_NAME}")

if __name__ == "__main__":
    main()
