# python making/private.py    Nothing private in the files, the commit messages or the history: keys, mail addresses, account folders, network addresses,
# commit authors, picture metadata. Ends with an error at the first kind found that is not in KNOWN. It cannot recognise a person's name; that is read by eye.
import re, subprocess as sp, sys, io, os
# In old versions, commit by commit: exactly so many lines, and only folders. A key, a mail address, a network address or one line more is still found.
KNOWN = {'fb2c0bb': (1, 'a temporary folder path without a name or account in it, in two lines since taken out (898bc61)'), '5d7ce12': (1, 'the same'), '898bc61': (2, 'takes those two lines out'),
         '52959bc': (1, "a link with this computer's home folder in it, taken along by the rescue commit; old versions may keep the path of a home folder (decided 24 December), the files of the named commit may not"), '85b6505': (1, 'takes that link out')}
PAT = {'key': r'BEGIN [A-Z ]*PRIVATE KEY|sk-ant-[A-Za-z0-9-]{8}|gh[pousr]_[A-Za-z0-9]{20}|AKIA[0-9A-Z]{16}|xox[bp]-[0-9A-Za-z-]{10}|hf_[A-Za-z0-9]{30}',
       'mail': r'[A-Za-z0-9._%+-]+@(?:[A-Za-z0-9-]+\.)+(?:com|org|net|edu|gov|de|uk|io|ai|eu|ch|at|nl)\b', 'folder': r'/(?:home|Users)/[a-z][a-z0-9_-]+/|/tmp/claude-[0-9]+',
       'address': r'(?<![\d.])(?:\d{1,3}\.){3}\d{1,3}(?![\d.])'}
OK = {'mail': r'noreply@anthropic\.com', 'address': r'127\.0\.0\.1|0\.0\.0\.0', 'folder': r'/home/v2/'}      # /home/v2/: the empty test home in order/tests/fresh.py
git = lambda *a: sp.run(['git', *a], capture_output=True, check=True).stdout
bad = []
def look(where, text, kinds=PAT):
    for k in kinds:
        for m in re.finditer(PAT[k], text):
            if k in OK and re.fullmatch(OK[k], m.group()): continue
            if k == 'address' and any(int(x) > 255 for x in m.group().split('.')): continue
            bad.append((k, where, m.group()[:60]))
names = git('ls-files', '-z').decode().split('\0')[:-1]; read = pics = 0
for n in names:
    if n == 'making/private.py': continue
    if os.path.islink(n): look(n + ' (a link)', os.readlink(n) + '/'); continue      # where it points to is text of the repository; what lies there is read under its own name
    try: b = open(n, 'rb').read()
    except FileNotFoundError: continue      # taken out here, not yet in a commit
    except OSError as e: bad.append(('unread', n, type(e).__name__)); continue
    if re.search(r'\.(jpe?g|png|webp|tiff?)$', n, re.I):
        pics += 1
        try:
            from PIL import Image
            im = Image.open(io.BytesIO(b)); gps = im.getexif().get(34853); look(n, ' '.join(f'{a}={v}' for a, v in [*im.info.items(), *im.getexif().items()] if isinstance(v, (str, bytes))))
            if gps: bad.append(('place', n, 'GPS'))
        except Exception as e: bad.append(('unread', n, str(e)[:50]))
    elif b'\0' not in b[:4000]: read += 1; look(n, b.decode('utf8', 'replace'), [k for k in PAT if k != 'address' or not n.startswith('making/tools/')])      # there: version numbers of packages
    else: look(n, b.decode('latin1'), ['folder', 'key'] if len(b) < 3e7 else [])
who = sorted(set(git('log', '--all', '--format=%an <%ae>%n%cn <%ce>').decode().split('\n')) - {''})
for w in who:
    if not re.search(r'noreply\.invalid>$', w): bad.append(('author', 'history', w))
look('commit messages', git('log', '--all', '--format=%B').decode('utf8', 'replace'))
old = {}; c = ''      # every line that ever came or went, by commit and kind; the versions of packages in making/tools are no addresses
HAS = {'key': ('PRIVATE KEY', 'sk-ant-', '_', 'AKIA', 'xox'), 'mail': '@', 'folder': ('/home/', '/Users/', '/tmp/claude-'), 'address': '.'}      # a line without one of these cannot match: saves minutes
GREP = r'/home/[a-z]+|/Users/|/tmp/claude-|PRIVATE KEY|sk-ant-|gh[pousr]_|AKIA|xox[bp]-|hf_[A-Za-z0-9]{30}|@([A-Za-z0-9-]+\.)+(com|org|net|edu|gov|de|uk|io|ai|eu|ch|at|nl)|(^|[^0-9.])([0-9]{1,3}\.){3}[0-9]{1,3}([^0-9.]|$)'
for l in git('log', '--all', '-p', '--no-textconv', '--format=C %h', '-G' + GREP, '--', '.', ':!making/private.py').decode('utf8', 'replace').split('\n'):
    if re.match(r'C [0-9a-f]{7,}$', l): c, f = l[2:9], ''
    elif re.match(r'(\+\+\+|---) [ab]/', l): f = l[6:]
    elif l[:1] in '+-':
        for k in PAT:
            if not any(q in l for q in HAS[k]) or k == 'address' and (l.count('.') < 3 or f.startswith('making/tools/')): continue
            if any(not (k in OK and re.fullmatch(OK[k], m.group())) and not (k == 'address' and any(int(x) > 255 for x in m.group().split('.'))) for m in re.finditer(PAT[k], l[1:] + '/' * (k == 'folder'))): old[c, k] = old.get((c, k), 0) + 1
for (h, k), n in old.items():
    if k == 'folder' and h in KNOWN and KNOWN[h][0] == n: print(f'known: {h}, {n} lines: {KNOWN[h][1]}')
    else: bad.append(('history', h, f'{n} lines with a {k}'))
print(f'{read} text files, {pics} pictures, {len(names)} in all; authors: {"; ".join(who)}')
for b in bad[:60]: print('FOUND', *b)
print('NOTHING PRIVATE FOUND' if not bad else f'{len(bad)} places to look at'); sys.exit(bool(bad))
