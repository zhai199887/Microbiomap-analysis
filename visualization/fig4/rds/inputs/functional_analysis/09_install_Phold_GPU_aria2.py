#!/usr/bin/env python3
"""Prepare the existing fig4_phold_gpu environment; download wheels to E using aria2.
No Conda create/update, no biological calculations, no deletion of inputs.
"""
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.parse as urlparse
import urllib.request as request
import zipfile
from email.parser import Parser
from html.parser import HTMLParser
from pathlib import Path

from packaging.requirements import Requirement
from packaging.tags import sys_tags
from packaging.utils import canonicalize_name, parse_wheel_filename
from packaging.version import Version

BASE = Path('/mnt/d/Virus/visualization/fig4/rds/inputs/functional_analysis')
WHEELS = BASE / 'databases/software/Phold_1.0.0_GPU_wheels'
TORCH_INDEX = 'https://download.pytorch.org/whl/cu128/'
PYPI = 'https://pypi.org/simple'
TORCH_VER = '2.7.1+cu128'
PHOLD_VER = '1.0.0'
TAG_ORDER = {tag: i for i, tag in enumerate(sys_tags())}


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def fetch(url):
    for attempt in range(3):
        try:
            req = request.Request(url, headers={'User-Agent': 'Figure4-wheel-preparation/1.0'})
            with request.urlopen(req, timeout=60) as resp:
                return resp.read()
        except OSError:
            if attempt == 2:
                raise
            time.sleep(3)


class Links(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.links = []

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == 'a' and 'href' in attrs and 'data-yanked' not in attrs:
            self.links.append(attrs['href'])


def sha_valid(h):
    return isinstance(h, str) and re.fullmatch(r'[0-9a-fA-F]{64}', h) is not None


def wheel_rank(filename, name, version):
    try:
        project, ver, _, tags = parse_wheel_filename(filename)
    except Exception:
        return None
    if canonicalize_name(project) != canonicalize_name(name) or ver != Version(version):
        return None
    return min((TAG_ORDER[t] for t in tags if t in TAG_ORDER), default=None)


def official_wheel(name, version, torch_only=False):
    """Use the CUDA 12.8 official index first, then exact PyPI release for dependencies."""
    page = TORCH_INDEX + canonicalize_name(name) + '/'
    choices = []
    try:
        parser = Links()
        parser.feed(fetch(page).decode('utf-8'))
        for link in parser.links:
            full = urlparse.urljoin(page, link)
            url, frag = urlparse.urldefrag(full)
            fn = urlparse.unquote(urlparse.urlparse(url).path.rsplit('/', 1)[-1])
            h = urlparse.parse_qs(frag).get('sha256', [None])[0]
            rank = wheel_rank(fn, name, version)
            if rank is not None and sha_valid(h):
                require(urlparse.urlparse(url).scheme == 'https', 'Non-HTTPS official wheel URL')
                choices.append((rank, {'name': canonicalize_name(name), 'version': version,
                                       'filename': fn, 'url': url, 'sha256': h.lower(),
                                       'source': page}))
    except OSError as e:
        print(f'Official CUDA index lookup for {name}: {e}', flush=True)
    if choices:
        return min(choices, key=lambda x: (x[0], x[1]['filename']))[1]
    require(not torch_only, 'No exact hashed Linux/Python wheel found on the official PyTorch cu128 index.')
    source = 'https://pypi.org/pypi/' + canonicalize_name(name) + '/' + version + '/json'
    data = json.loads(fetch(source))
    for f in data['urls']:
        if f.get('yanked') or f.get('packagetype') != 'bdist_wheel':
            continue
        rank = wheel_rank(f['filename'], name, version)
        h = f.get('digests', {}).get('sha256')
        if rank is not None and sha_valid(h):
            choices.append((rank, {'name': canonicalize_name(name), 'version': version,
                                   'filename': f['filename'], 'url': f['url'],
                                   'sha256': h.lower(), 'source': source}))
    require(choices, f'No compatible hashed wheel: {name}=={version}')
    return min(choices, key=lambda x: (x[0], x[1]['filename']))[1]


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def atomic_json(path, data):
    temp = path.with_suffix(path.suffix + '.tmp')
    temp.write_text(json.dumps(data, indent=2) + '\n', encoding='utf-8')
    os.replace(temp, path)


def download(item):
    fn, expected = item['filename'], item['sha256']
    require(Path(fn).name == fn and fn.endswith('.whl') and sha_valid(expected), 'Invalid wheel plan entry')
    require(urlparse.urlparse(item['url']).scheme == 'https', 'Non-HTTPS wheel URL')
    target = WHEELS / fn
    control = WHEELS / (fn + '.aria2')
    if target.exists() and not control.exists():
        if digest(target) == expected:
            print(f'REUSE verified wheel: {fn}', flush=True)
            return target
        moved = target.with_name(fn + '.bad_' + str(time.time_ns()))
        target.rename(moved)
        print(f'Existing file failed checksum; retained as {moved.name}', flush=True)
    cmd = ['aria2c', '-x', '16', '-s', '16', '-k', '1M', '-c',
           '--auto-file-renaming=false', '--allow-overwrite=false', '--file-allocation=none',
           '--check-integrity=true', '--checksum=sha-256=' + expected,
           '--max-tries=10', '--retry-wait=5', '--connect-timeout=30', '--timeout=60',
           '--summary-interval=15', '--dir=' + str(WHEELS), '--out=' + fn, item['url']]
    subprocess.run(cmd, check=True)
    require(target.is_file() and not control.exists(), f'Download not complete: {fn}')
    require(digest(target) == expected, f'SHA256 mismatch: {fn}')
    print(f'PASS SHA256: {fn}', flush=True)
    return target


def wheel_requires(path):
    with zipfile.ZipFile(path) as z:
        names = [x for x in z.namelist() if x.endswith('.dist-info/METADATA')]
        require(len(names) == 1, f'Ambiguous wheel metadata: {path}')
        return Parser().parsestr(z.read(names[0]).decode('utf-8')).get_all('Requires-Dist', [])


def report_item(item):
    info = item['download_info']
    url = info['url']
    archive = info.get('archive_info', {})
    h = archive.get('hashes', {}).get('sha256')
    if not h and archive.get('hash', '').startswith('sha256='):
        h = archive['hash'].split('=', 1)[1]
    fn = urlparse.unquote(urlparse.urlparse(url).path.rsplit('/', 1)[-1])
    require(sha_valid(h), f'Missing SHA256 in pip report: {fn}')
    return {'name': canonicalize_name(item['metadata']['name']), 'version': item['metadata']['version'],
            'filename': fn, 'url': url, 'sha256': h.lower(), 'source': 'pip dependency report / PyPI'}


def main():
    require(sys.platform == 'linux' and sys.version_info[:2] == (3, 11), 'Use existing fig4_phold_gpu Linux Python 3.11.')
    require(Path(sys.prefix).name == 'fig4_phold_gpu', 'Activate fig4_phold_gpu first.')
    require(shutil.which('aria2c'), 'aria2c not on PATH.')
    require(subprocess.check_output(['foldseek', 'version'], text=True).strip() == '10.941cd33', 'Incorrect Foldseek version.')
    require(BASE.is_dir(), 'E drive project not available.')
    require(shutil.disk_usage('/mnt/c').free >= 25*1024**3, 'Less than 25 GiB free on C drive.')
    WHEELS.mkdir(parents=True, exist_ok=True)
    require(shutil.disk_usage(WHEELS).free >= 15*1024**3, 'Less than 15 GiB free on E drive.')
    print(f'Wheel directory: {WHEELS}', flush=True)
    # The CUDA wheel metadata is the authority for exact GPU dependency versions.
    print('[1/5] Download exact official torch 2.7.1+cu128 wheel (aria2)', flush=True)
    torch = official_wheel('torch', TORCH_VER, torch_only=True)
    torch_path = download(torch)
    gpu = [torch]
    seen = {'torch'}
    print('[2/5] Read torch metadata; download exact NVIDIA CUDA and Triton wheels (aria2)', flush=True)
    for text in wheel_requires(torch_path):
        dep = Requirement(text)
        name = canonicalize_name(dep.name)
        if dep.marker and not dep.marker.evaluate({'extra': ''}):
            continue
        if not (name.startswith('nvidia-') or name == 'triton'):
            continue
        pins = list(dep.specifier)
        require(len(pins) == 1 and pins[0].operator == '==' and '*' not in pins[0].version,
                f'Expected an exact CUDA dependency pin: {dep}')
        if name not in seen:
            gpu.append(official_wheel(name, pins[0].version))
            seen.add(name)
    require(len(gpu) > 5, 'Expected multiple CUDA dependencies in torch metadata.')
    atomic_json(WHEELS/'gpu_wheel_sources.json', gpu)
    print(f'Found {len(gpu)} GPU-related wheel files (including torch).', flush=True)
    gpu_paths = [torch_path]
    for i, item in enumerate(gpu[1:], 2):
        print(f'GPU wheel {i}/{len(gpu)}: {item["name"]}=={item["version"]}', flush=True)
        gpu_paths.append(download(item))

    # pip only resolves the remaining dependencies; the major wheels are provided locally.
    print('[3/5] Resolve remaining Phold dependencies, save wheel URLs and SHA256', flush=True)
    report = WHEELS/'pip_resolver_report.json'
    lock = WHEELS/'install_wheel_manifest.json'
    if lock.exists():
        plan = json.loads(lock.read_text(encoding='utf-8'))
        actual = {x['filename']: x['sha256'] for x in plan}
        require(all(actual.get(x['filename']) == x['sha256'] for x in gpu), 'Existing install manifest has different GPU wheels.')
        require(any(x['name']=='phold' and x['version']==PHOLD_VER for x in plan) or
                subprocess.run([sys.executable, '-c', 'from importlib.metadata import version; assert version("phold")=="1.0.0"'],
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode == 0,
                'Existing manifest does not identify Phold 1.0.0.')
        print('REUSE saved dependency manifest', flush=True)
    else:
        subprocess.run([sys.executable, '-m', 'pip', '--disable-pip-version-check', 'install',
                        '--dry-run', '--report', str(report), '--only-binary=:all:', '--no-cache-dir',
                        '--index-url', PYPI, '--find-links', str(WHEELS),
                        *map(str, gpu_paths), 'phold==1.0.0', 'transformers>=4.34,<5', 'numpy<2'], check=True)
        planned = {x['filename']: x for x in gpu}
        for item in json.loads(report.read_text(encoding='utf-8'))['install']:
            info = item['download_info']
            if urlparse.urlparse(info['url']).scheme == 'file':
                fn = urlparse.unquote(urlparse.urlparse(info['url']).path.rsplit('/', 1)[-1])
                # Local GPU packages are already verified; other local packages must have hash provenance.
                if fn in planned:
                    continue
                x = report_item(item)
                require((WHEELS/fn).is_file() and digest(WHEELS/fn) == x['sha256'], f'Unverified local wheel: {fn}')
                x['url'] = 'file-local'
            else:
                x = report_item(item)
            require(wheel_rank(x['filename'], x['name'], x['version']) is not None, 'Incompatible planned wheel: '+x['filename'])
            if x['name']=='torch':
                require(x['version']==TORCH_VER, 'Resolver attempted to change CUDA torch.')
            planned[x['filename']] = x
        plan = list(planned.values())
        atomic_json(lock, plan)
    print('[4/5] Download all remaining wheel files with aria2, then install OFFLINE', flush=True)
    paths = []
    for i, item in enumerate(plan, 1):
        print(f'Wheel {i}/{len(plan)}: {item["filename"]}', flush=True)
        if item['url']=='file-local':
            p = WHEELS/item['filename']
            require(p.is_file() and digest(p)==item['sha256'], f'Local wheel missing or modified: {p}')
        else:
            p = download(item)
        paths.append(p)
    subprocess.run([sys.executable, '-m', 'pip', '--disable-pip-version-check', 'install',
                    '--no-index', '--no-cache-dir', '--only-binary=:all:', '--find-links', str(WHEELS),
                    *map(str, paths), 'phold==1.0.0', 'torch==2.7.1+cu128', 'transformers>=4.34,<5', 'numpy<2'], check=True)
    print('[5/5] Verify installed dependencies and GPU operation', flush=True)
    subprocess.run([sys.executable, '-m', 'pip', 'check'], check=True)
    subprocess.run(['phold', '--version'], check=True)
    subprocess.run(['foldseek', 'version'], check=True)
    test = '''from importlib.metadata import version
import torch
assert version('phold') == '1.0.0'
assert torch.__version__ == '2.7.1+cu128' and torch.version.cuda == '12.8'
print('Phold:', version('phold'))
print('PyTorch:', torch.__version__)
print('CUDA:', torch.version.cuda)
assert torch.cuda.is_available(), 'CUDA unavailable'
print('GPU:', torch.cuda.get_device_name(0))
print('Capability:', torch.cuda.get_device_capability(0))
x=torch.randn(1024,1024,device='cuda',dtype=torch.float16)
y=x@x
torch.cuda.synchronize()
assert torch.isfinite(y).all().item()
print('GPU test:', tuple(y.shape))
print('SUCCESS: GPU computation verified.')
'''
    subprocess.run([sys.executable, '-c', test], check=True)
    with (WHEELS/'pip_freeze.txt').open('w', encoding='utf-8') as f:
        subprocess.run([sys.executable, '-m', 'pip', 'freeze', '--all'], stdout=f, check=True)
    print('SUCCESS: Phold 1.0.0 GPU environment ready. Wheel archive and manifest preserved on E drive.', flush=True)


if __name__ == '__main__':
    main()
