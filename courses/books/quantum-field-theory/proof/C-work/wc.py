import re,sys
sys.path.insert(0,'/home/oskar/Projects/examples-wt/books-qft/site')
import book_check as b
for f in sys.argv[1:]:
    text=open(f).read()
    print(f, len(re.findall(r"\w+", re.sub(r"</?[A-Za-z][A-Za-z0-9]*(?:\s[^<>]*)?>", " ", text))))
