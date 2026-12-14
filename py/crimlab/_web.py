# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""The network clients of the R package, through the same kernels.

The request each client makes and the reading of each answer are those of
clab_jrun() (cli/jweb.inc), shared with the command line and every binding;
this module only moves bytes, with the standard library (``urllib``):
https:// unless the address given is http://, certificates and host names
verified (the default SSL context), redirects followed here and only to the
same host (``www.`` added or dropped), never from https to http, the whole
request within its ``wait`` seconds, the body cut at its ``max`` bytes, the
User-Agent ``crimlab/<version> (+https://crimlab.dev)`` and no other header
of ours; nothing is cached, nothing else is sent.

Every client takes ``fetch``: a function of one request (a dict: ``url``,
``hdr``, ``wait``, ``max``, ``redir``, ``head``, ``dest``) returning its
answer (a dict: ``code``, ``body`` text, ``loc``, ``after``, ``err``,
``tmo``), in place of this module's; and ``resp``: answers saved before,
used first, in order. With both, nothing goes to the network.
"""

from __future__ import annotations

import json
import time
import urllib.error
import urllib.parse
import urllib.request
from typing import Any, Callable, Optional

from . import _clab
from ._util import jarg, jnum

Fetch = Callable[[dict], dict]


class _Stay(urllib.request.HTTPRedirectHandler):
    """Redirects are not followed by urllib: run() follows them."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):  # noqa: ANN001
        return None


def _same(a: str, b: str) -> bool:
    return a == b or "www." + a == b or a == "www." + b


def fetch(q: dict) -> dict:
    """One request of a client, by the standard library."""
    url = q["url"]
    end = time.monotonic() + float(q.get("wait", 60))
    cap = float(q.get("max", 67108864))
    hops = int(q.get("redir", 5))
    opener = urllib.request.build_opener(_Stay)
    a: dict = {"url": url}
    for hop in range(hops + 1):
        p = urllib.parse.urlsplit(url)
        if p.scheme not in ("https", "http"):
            return {**a, "err": "not an address the transport can ask: " + url}
        r = urllib.request.Request(url, method="HEAD" if q.get("head") else "GET", headers=q.get("hdr", {}))
        left = end - time.monotonic()
        if left <= 0:
            return {**a, "err": "timed out", "tmo": True}
        try:
            resp = opener.open(r, timeout=left)
        except urllib.error.HTTPError as e:
            resp = e
        except (urllib.error.URLError, OSError) as e:
            why = str(getattr(e, "reason", e))
            return {**a, "err": why, "tmo": "timed out" in why.lower()}
        code = resp.getcode() or 0
        loc = resp.headers.get("Location") if resp.headers else None
        after = resp.headers.get("Retry-After") if resp.headers else None
        if 300 <= code < 400 and code != 304 and loc and hops > 0:
            resp.close()
            nx = urllib.parse.urljoin(url, loc)
            n = urllib.parse.urlsplit(nx)
            if hop >= hops:
                return {**a, "err": f"more than {hops} redirects"}
            if p.scheme == "https" and n.scheme != "https":
                return {**a, "err": "a redirect from https:// to " + nx + " refused"}
            if not _same((p.hostname or "").lower(), (n.hostname or "").lower()):
                return {**a, "err": "a redirect to another server refused: " + nx}
            url = nx
            continue
        got, out = 0, []
        dest = open(q["dest"], "wb") if q.get("dest") else None
        try:
            while True:
                if time.monotonic() > end:
                    return {**a, "err": "timed out", "tmo": True}
                # read1(): what has come, up to 64 KiB, so that the deadline
                # is checked between reads however slowly the server sends
                # (read() waits for all 64 KiB of a server that trickles)
                b = getattr(resp, "read1", resp.read)(65536)
                if not b:
                    break
                got += len(b)
                if got > cap:
                    return {**a, "err": f"the answer is larger than the {int(cap)} bytes allowed"}
                if dest is not None:
                    dest.write(b)
                else:
                    out.append(b)
        except OSError as e:
            return {**a, "err": str(e), "tmo": "timed out" in str(e).lower()}
        finally:
            resp.close()
            if dest is not None:
                dest.close()
        a["code"] = code
        if dest is None:
            a["body"] = b"".join(out).decode("utf-8", "replace")
        if loc:
            a["loc"] = loc
        if after:
            a["after"] = after
        return a
    return {**a, "err": f"more than {hops} redirects"}


def run(fn: str, kw: dict, fetch_: Optional[Fetch] = None, resp: Optional[list] = None) -> Any:
    """fn of clab_jrun() with the arguments kw, its requests answered from
    resp, then by fetch_ (this module's fetch() when None)."""
    from ._out import wrap

    a = {k: jarg(v) for k, v in kw.items() if v is not None}
    saved = list(resp or [])
    if fn != "srcls":  # srcls() asks nothing and takes no resp
        a["resp"] = []
    get = fetch_ or fetch
    for _ in range(10001):
        r = json.loads(_clab.jrun(fn, json.dumps(a, allow_nan=False)))
        if not (isinstance(r, dict) and list(r) == ["_req"]):
            return wrap(jnum(json.loads(json.dumps(r), parse_int=float)))
        q = r["_req"]
        if saved:
            ans = saved.pop(0)
            if q.get("dest") and "body" in ans:
                with open(q["dest"], "wb") as f:
                    f.write(ans["body"].encode("utf-8"))
                ans = {k: v for k, v in ans.items() if k != "body"}
        else:
            if q.get("pause"):
                time.sleep(float(q["pause"]))
            ans = get(q)
        a["resp"].append(ans)
    raise ValueError(f"{fn}: more than 10000 requests.")


def ckanres(portal: Any, id: Any, fetch: Optional[Fetch] = None, resp: Optional[list] = None) -> Any:  # noqa: A002
    """The files of a CKAN dataset: R's ``ckanres()``; see its help page.


    .. rdoc begin

    Returns
    -------
    ``ckanres()`` a data frame with a row per file: ``name``, ``format``, ``url`` and
    ``modified`` (character, as the portal writes them; ``modified`` is the
    last-modified time, else the creation time, as text) and ``bytes`` (numeric; ``NA``
    where the portal does not say). ``ckanls()`` a data frame with a row per dataset:
    ``id`` and ``title`` (character), ``files`` (integer, their number) and ``licence``
    (character, the portal's licence title). ``socres()`` and ``arcres()`` a list:
    ``name`` (character), ``url`` (the CSV export, or the GeoJSON query of every row
    and field), ``columns`` (character, their names), ``updated`` (a ``POSIXct``, or
    ``NA``), and for a layer ``rows`` and ``max`` (numeric: the row count and the most
    rows one query returns). ``srcget()``, invisibly, a list: ``path`` (character),
    ``bytes`` (numeric, file size), ``sha256`` (character, 64 hexadecimal digits) and
    ``url``. ``scres()`` the address of the table's zipped CSV file (one string).
    ``srcls()`` a data frame: ``key``, ``publisher``, ``what``, ``kind`` (``"ckan"``,
    ``"socrata"``, ``"arcgis"``, ``"statcan"``, ``"url"`` or ``"page"``), ``portal``
    and ``id``. ``srcurl()`` one address: for a CKAN dataset the first CSV file's (else
    the first file's), for a page or a portal its own. Without the internet, or when
    the publisher does not answer, a message saying why and an invisible ``NULL`` (no
    error).

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    Nothing is cached and nothing about a dataset is fixed in the package: a file the
    publisher has replaced is the one found. The files are the publisher's, under the
    licence the publisher states on its portal (``ckanls()`` gives it for a CKAN
    dataset); read it before redistributing a file. As stated by the publishers in
    November 2026: the City of Toronto's datasets are under the Open Government Licence - Toronto, Ontario's under the Open Government Licence - Ontario, Montreal's under
    Creative Commons Attribution 4.0, Statistics Canada's under the Statistics Canada
    Open Licence, the United Kingdom's police data under the Open Government Licence
    v3.0 and the Los Angeles crime data under the Creative Commons CC0 1.0 public
    domain dedication; the Chicago data refer to the City of Chicago's terms of use,
    and the New York City datasets name no licence in their metadata (see the portal's
    terms). A licence can change: the portal's statement is the one that applies.

    The sources of ``srcls()``. In Canada: the Toronto Police Service's public safety
    data (ArcGIS layers: major crime indicators, homicides, shootings, neighbourhood
    crime rates, race-based data on use of force and on arrests and strip searches,
    Mental Health Act apprehensions), the City of Toronto's police annual statistical
    report and Montreal's criminal acts (CKAN), Ontario's data on people in custody
    (the Jahn settlement data), on use of force in correctional institutions and on
    people under correctional supervision (CKAN), Statistics Canada's tables of
    police-reported crime, the crime severity index, homicide, hate crime, adult
    criminal courts and correctional services, the director's reports of Ontario's
    Special Investigations Unit (one page each: ``ovrget()``) and the Vancouver Police
    Department's crime data, which is behind a form that accepts its terms. In the
    United States: the police departments of New York City, Chicago and Los Angeles
    (Socrata), the Crime Data Explorer of the Federal Bureau of Investigation and the
    National Crime Victimization Survey (pages). Elsewhere: the latest archive of the
    United Kingdom's street-level crime, outcomes and stop and search (over a
    gigabyte), Eurostat's police-recorded offences, and the open datasets of the New
    South Wales Bureau of Crime Statistics and Research (a page). The last rows are
    portals to search with ``ckanls()``: Canada, Ontario, Toronto, Montreal, the United
    Kingdom and Australia. A source with no file of its own (a page, a portal) resolves
    to its address.

    An ArcGIS layer returns at most ``max`` rows to one query (the layer's own limit,
    1000 or 2000 as a rule): ``arcres()`` reports that limit and the layer's row count,
    and a larger layer is read in pages by adding ``&resultOffset=`` to the address.

    Errors: a ``portal``, ``domain``, ``layer`` or ``url`` that is not one ``http://``
    or ``https://`` address (a ``domain`` may be a bare host name); an ``id``, ``q`` or
    ``key`` that is not one non-empty string; a ``pid`` that is not a table number; a
    portal that cannot be reached, does not answer in time or answers with an error; an
    answer that is not what that kind of portal sends; a dataset the portal does not
    have; a ``dest`` that is not one file path, or that exists without ``over = TRUE``; a
    ``key`` ``srcls()`` does not list.

    **Other languages**

    The function is in the command line (``crimlab ckanres ...``) and in the Python, Go,
    Rust, Java and JavaScript bindings, by the same name and arguments. There the
    request it makes and the reading of each answer are the package's C++ code
    (cli/jweb.inc; R keeps its own reading and base R's download functions, and
    reference cases check that both give the same result from the same answers). The
    bytes are moved by each language's standard library (Python ``urllib``, Go
    ``net/http``, Java ``java.net.http``, JavaScript ``fetch()``); the command line and
    the Rust crate fetch over https through noqtis when built with it, else through the
    system's libcurl, loaded when needed, else refuse with "built without HTTPS
    support: install noqtis and rebuild, or pass a saved response" (``crimlab -V`` names
    the transport). Each also runs from saved answers (``crimlab -r FILE``, the argument
    ``resp``) and from a fetch function of the caller's. Each sends the User-Agent
    ``crimlab/<version> (+https://crimlab.dev)`` and no other header of its own,
    verifies certificates and host names, follows redirects only to the same host and
    never from https to http, and keeps nothing but what R keeps. noqtis speaks TLS 1.3
    only: until it speaks TLS 1.2 its transport cannot reach the hosts that offer
    nothing newer (Statistics Canada's www150.statcan.gc.ca and the Socrata portals of
    New York City, Chicago and Los Angeles, as of November 2026); libcurl and the
    standard libraries can. R's fetching of a large file in chunks that a later call
    continues is R's alone: elsewhere a file comes in one request, tried again as R
    tries it.

    **Requests**

    Each call makes these HTTP GET requests and nothing else (no key, no cookie, no
    cache): ``ckanres()`` ``<portal>/api/3/action/package_show?id=``; ``ckanls()``
    ``<portal>/api/3/action/package_search?q=&rows=``; ``socres()``
    ``https://<domain>/api/views/<id>.json``; ``arcres()`` ``<layer>?f=json`` and
    ``<layer>/query?where=1=1&returnCountOnly=true&f=json``; ``scres()``
    ``https://www150.statcan.gc.ca/t1/wds/rest/getFullTableDownloadCSV/``
    ``<pid>/<lang>``; ``srcurl()`` the request of its source's kind (none for a page or
    a portal); ``srcget()`` ``url`` itself, written in a new folder beside ``dest``
    that only the user can open and renamed to ``dest`` only when complete. A metadata
    request waits at most 60 seconds. When a portal is unreachable, slow or answers
    with an error or with something that is not its JSON, the call stops with an error
    naming the host; nothing is returned and no file is left at ``dest``. ``srcls()``
    makes no request.

    **Large files and poor connections**

    ``srcget()`` tries a failed request again and fetches a large file in chunks that a
    later call continues; see this section of ``odtab()``.

    **References**

    Wilkinson, M. D., Dumontier, M., Aalbersberg, I. J., Appleton, G., et al. (2016).
    The FAIR Guiding Principles for scientific data management and stewardship.
    *Scientific Data*, 3, 160018. `https://doi.org/10.1038/sdata.2016.18
    <https://doi.org/10.1038/sdata.2016.18>`__

    CKAN Association. *CKAN API guide*. `https://docs.ckan.org/en/latest/api/
    <https://docs.ckan.org/en/latest/api/>`__

    Tyler Technologies. *Socrata Open Data API: API endpoints*.
    `https://dev.socrata.com/docs/endpoints <https://dev.socrata.com/docs/endpoints>`__

    Esri. *ArcGIS REST APIs*. `https://developers.arcgis.com/rest/
    <https://developers.arcgis.com/rest/>`__

    Statistics Canada. *Web Data Service (WDS) user guide*.
    `https://www.statcan.gc.ca/en/developers/wds/user-guide
    <https://www.statcan.gc.ca/en/developers/wds/user-guide>`__

    Eurostat. *Web services: access to the data by API (SDMX 2.1)*.
    `https://ec.europa.eu/eurostat/web/main/data/web-services
    <https://ec.europa.eu/eurostat/web/main/data/web-services>`__

    .. rdoc end

    """
    return run("ckanres", {"portal": portal, "id": id}, fetch, resp)


def ckanls(portal: Any, q: Any, rows: Any = None, fetch: Optional[Fetch] = None,
           resp: Optional[list] = None) -> Any:
    """A search of a CKAN portal: R's ``ckanls()``.


    .. rdoc begin

    Parameters
    ----------
    portal
        The address of a CKAN portal, such as ``"https://data.ontario.ca"``.
    q
        Search words, one string.
    rows
        The most datasets ``ckanls()`` returns, a whole number from 1 to 1000 (default
        50).

    Returns
    -------
    ``ckanres()`` a data frame with a row per file: ``name``, ``format``, ``url`` and
    ``modified`` (character, as the portal writes them; ``modified`` is the
    last-modified time, else the creation time, as text) and ``bytes`` (numeric; ``NA``
    where the portal does not say). ``ckanls()`` a data frame with a row per dataset:
    ``id`` and ``title`` (character), ``files`` (integer, their number) and ``licence``
    (character, the portal's licence title). ``socres()`` and ``arcres()`` a list:
    ``name`` (character), ``url`` (the CSV export, or the GeoJSON query of every row
    and field), ``columns`` (character, their names), ``updated`` (a ``POSIXct``, or
    ``NA``), and for a layer ``rows`` and ``max`` (numeric: the row count and the most
    rows one query returns). ``srcget()``, invisibly, a list: ``path`` (character),
    ``bytes`` (numeric, file size), ``sha256`` (character, 64 hexadecimal digits) and
    ``url``. ``scres()`` the address of the table's zipped CSV file (one string).
    ``srcls()`` a data frame: ``key``, ``publisher``, ``what``, ``kind`` (``"ckan"``,
    ``"socrata"``, ``"arcgis"``, ``"statcan"``, ``"url"`` or ``"page"``), ``portal``
    and ``id``. ``srcurl()`` one address: for a CKAN dataset the first CSV file's (else
    the first file's), for a page or a portal its own. Without the internet, or when
    the publisher does not answer, a message saying why and an invisible ``NULL`` (no
    error).

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    Nothing is cached and nothing about a dataset is fixed in the package: a file the
    publisher has replaced is the one found. The files are the publisher's, under the
    licence the publisher states on its portal (``ckanls()`` gives it for a CKAN
    dataset); read it before redistributing a file. As stated by the publishers in
    November 2026: the City of Toronto's datasets are under the Open Government Licence - Toronto, Ontario's under the Open Government Licence - Ontario, Montreal's under
    Creative Commons Attribution 4.0, Statistics Canada's under the Statistics Canada
    Open Licence, the United Kingdom's police data under the Open Government Licence
    v3.0 and the Los Angeles crime data under the Creative Commons CC0 1.0 public
    domain dedication; the Chicago data refer to the City of Chicago's terms of use,
    and the New York City datasets name no licence in their metadata (see the portal's
    terms). A licence can change: the portal's statement is the one that applies.

    The sources of ``srcls()``. In Canada: the Toronto Police Service's public safety
    data (ArcGIS layers: major crime indicators, homicides, shootings, neighbourhood
    crime rates, race-based data on use of force and on arrests and strip searches,
    Mental Health Act apprehensions), the City of Toronto's police annual statistical
    report and Montreal's criminal acts (CKAN), Ontario's data on people in custody
    (the Jahn settlement data), on use of force in correctional institutions and on
    people under correctional supervision (CKAN), Statistics Canada's tables of
    police-reported crime, the crime severity index, homicide, hate crime, adult
    criminal courts and correctional services, the director's reports of Ontario's
    Special Investigations Unit (one page each: ``ovrget()``) and the Vancouver Police
    Department's crime data, which is behind a form that accepts its terms. In the
    United States: the police departments of New York City, Chicago and Los Angeles
    (Socrata), the Crime Data Explorer of the Federal Bureau of Investigation and the
    National Crime Victimization Survey (pages). Elsewhere: the latest archive of the
    United Kingdom's street-level crime, outcomes and stop and search (over a
    gigabyte), Eurostat's police-recorded offences, and the open datasets of the New
    South Wales Bureau of Crime Statistics and Research (a page). The last rows are
    portals to search with ``ckanls()``: Canada, Ontario, Toronto, Montreal, the United
    Kingdom and Australia. A source with no file of its own (a page, a portal) resolves
    to its address.

    An ArcGIS layer returns at most ``max`` rows to one query (the layer's own limit,
    1000 or 2000 as a rule): ``arcres()`` reports that limit and the layer's row count,
    and a larger layer is read in pages by adding ``&resultOffset=`` to the address.

    Errors: a ``portal``, ``domain``, ``layer`` or ``url`` that is not one ``http://``
    or ``https://`` address (a ``domain`` may be a bare host name); an ``id``, ``q`` or
    ``key`` that is not one non-empty string; a ``pid`` that is not a table number; a
    portal that cannot be reached, does not answer in time or answers with an error; an
    answer that is not what that kind of portal sends; a dataset the portal does not
    have; a ``dest`` that is not one file path, or that exists without ``over = TRUE``; a
    ``key`` ``srcls()`` does not list.

    **Other languages**

    The function is in the command line (``crimlab ckanres ...``) and in the Python, Go,
    Rust, Java and JavaScript bindings, by the same name and arguments. There the
    request it makes and the reading of each answer are the package's C++ code
    (cli/jweb.inc; R keeps its own reading and base R's download functions, and
    reference cases check that both give the same result from the same answers). The
    bytes are moved by each language's standard library (Python ``urllib``, Go
    ``net/http``, Java ``java.net.http``, JavaScript ``fetch()``); the command line and
    the Rust crate fetch over https through noqtis when built with it, else through the
    system's libcurl, loaded when needed, else refuse with "built without HTTPS
    support: install noqtis and rebuild, or pass a saved response" (``crimlab -V`` names
    the transport). Each also runs from saved answers (``crimlab -r FILE``, the argument
    ``resp``) and from a fetch function of the caller's. Each sends the User-Agent
    ``crimlab/<version> (+https://crimlab.dev)`` and no other header of its own,
    verifies certificates and host names, follows redirects only to the same host and
    never from https to http, and keeps nothing but what R keeps. noqtis speaks TLS 1.3
    only: until it speaks TLS 1.2 its transport cannot reach the hosts that offer
    nothing newer (Statistics Canada's www150.statcan.gc.ca and the Socrata portals of
    New York City, Chicago and Los Angeles, as of November 2026); libcurl and the
    standard libraries can. R's fetching of a large file in chunks that a later call
    continues is R's alone: elsewhere a file comes in one request, tried again as R
    tries it.

    **Requests**

    Each call makes these HTTP GET requests and nothing else (no key, no cookie, no
    cache): ``ckanres()`` ``<portal>/api/3/action/package_show?id=``; ``ckanls()``
    ``<portal>/api/3/action/package_search?q=&rows=``; ``socres()``
    ``https://<domain>/api/views/<id>.json``; ``arcres()`` ``<layer>?f=json`` and
    ``<layer>/query?where=1=1&returnCountOnly=true&f=json``; ``scres()``
    ``https://www150.statcan.gc.ca/t1/wds/rest/getFullTableDownloadCSV/``
    ``<pid>/<lang>``; ``srcurl()`` the request of its source's kind (none for a page or
    a portal); ``srcget()`` ``url`` itself, written in a new folder beside ``dest``
    that only the user can open and renamed to ``dest`` only when complete. A metadata
    request waits at most 60 seconds. When a portal is unreachable, slow or answers
    with an error or with something that is not its JSON, the call stops with an error
    naming the host; nothing is returned and no file is left at ``dest``. ``srcls()``
    makes no request.

    **Large files and poor connections**

    ``srcget()`` tries a failed request again and fetches a large file in chunks that a
    later call continues; see this section of ``odtab()``.

    **References**

    Wilkinson, M. D., Dumontier, M., Aalbersberg, I. J., Appleton, G., et al. (2016).
    The FAIR Guiding Principles for scientific data management and stewardship.
    *Scientific Data*, 3, 160018. `https://doi.org/10.1038/sdata.2016.18
    <https://doi.org/10.1038/sdata.2016.18>`__

    CKAN Association. *CKAN API guide*. `https://docs.ckan.org/en/latest/api/
    <https://docs.ckan.org/en/latest/api/>`__

    Tyler Technologies. *Socrata Open Data API: API endpoints*.
    `https://dev.socrata.com/docs/endpoints <https://dev.socrata.com/docs/endpoints>`__

    Esri. *ArcGIS REST APIs*. `https://developers.arcgis.com/rest/
    <https://developers.arcgis.com/rest/>`__

    Statistics Canada. *Web Data Service (WDS) user guide*.
    `https://www.statcan.gc.ca/en/developers/wds/user-guide
    <https://www.statcan.gc.ca/en/developers/wds/user-guide>`__

    Eurostat. *Web services: access to the data by API (SDMX 2.1)*.
    `https://ec.europa.eu/eurostat/web/main/data/web-services
    <https://ec.europa.eu/eurostat/web/main/data/web-services>`__

    .. rdoc end

    """
    return run("ckanls", {"portal": portal, "q": q, "rows": rows}, fetch, resp)


def socres(domain: Any, id: Any, fetch: Optional[Fetch] = None, resp: Optional[list] = None) -> Any:  # noqa: A002
    """A Socrata dataset and the address of its CSV export: R's ``socres()``.


    .. rdoc begin

    Returns
    -------
    ``ckanres()`` a data frame with a row per file: ``name``, ``format``, ``url`` and
    ``modified`` (character, as the portal writes them; ``modified`` is the
    last-modified time, else the creation time, as text) and ``bytes`` (numeric; ``NA``
    where the portal does not say). ``ckanls()`` a data frame with a row per dataset:
    ``id`` and ``title`` (character), ``files`` (integer, their number) and ``licence``
    (character, the portal's licence title). ``socres()`` and ``arcres()`` a list:
    ``name`` (character), ``url`` (the CSV export, or the GeoJSON query of every row
    and field), ``columns`` (character, their names), ``updated`` (a ``POSIXct``, or
    ``NA``), and for a layer ``rows`` and ``max`` (numeric: the row count and the most
    rows one query returns). ``srcget()``, invisibly, a list: ``path`` (character),
    ``bytes`` (numeric, file size), ``sha256`` (character, 64 hexadecimal digits) and
    ``url``. ``scres()`` the address of the table's zipped CSV file (one string).
    ``srcls()`` a data frame: ``key``, ``publisher``, ``what``, ``kind`` (``"ckan"``,
    ``"socrata"``, ``"arcgis"``, ``"statcan"``, ``"url"`` or ``"page"``), ``portal``
    and ``id``. ``srcurl()`` one address: for a CKAN dataset the first CSV file's (else
    the first file's), for a page or a portal its own. Without the internet, or when
    the publisher does not answer, a message saying why and an invisible ``NULL`` (no
    error).

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    Nothing is cached and nothing about a dataset is fixed in the package: a file the
    publisher has replaced is the one found. The files are the publisher's, under the
    licence the publisher states on its portal (``ckanls()`` gives it for a CKAN
    dataset); read it before redistributing a file. As stated by the publishers in
    November 2026: the City of Toronto's datasets are under the Open Government Licence - Toronto, Ontario's under the Open Government Licence - Ontario, Montreal's under
    Creative Commons Attribution 4.0, Statistics Canada's under the Statistics Canada
    Open Licence, the United Kingdom's police data under the Open Government Licence
    v3.0 and the Los Angeles crime data under the Creative Commons CC0 1.0 public
    domain dedication; the Chicago data refer to the City of Chicago's terms of use,
    and the New York City datasets name no licence in their metadata (see the portal's
    terms). A licence can change: the portal's statement is the one that applies.

    The sources of ``srcls()``. In Canada: the Toronto Police Service's public safety
    data (ArcGIS layers: major crime indicators, homicides, shootings, neighbourhood
    crime rates, race-based data on use of force and on arrests and strip searches,
    Mental Health Act apprehensions), the City of Toronto's police annual statistical
    report and Montreal's criminal acts (CKAN), Ontario's data on people in custody
    (the Jahn settlement data), on use of force in correctional institutions and on
    people under correctional supervision (CKAN), Statistics Canada's tables of
    police-reported crime, the crime severity index, homicide, hate crime, adult
    criminal courts and correctional services, the director's reports of Ontario's
    Special Investigations Unit (one page each: ``ovrget()``) and the Vancouver Police
    Department's crime data, which is behind a form that accepts its terms. In the
    United States: the police departments of New York City, Chicago and Los Angeles
    (Socrata), the Crime Data Explorer of the Federal Bureau of Investigation and the
    National Crime Victimization Survey (pages). Elsewhere: the latest archive of the
    United Kingdom's street-level crime, outcomes and stop and search (over a
    gigabyte), Eurostat's police-recorded offences, and the open datasets of the New
    South Wales Bureau of Crime Statistics and Research (a page). The last rows are
    portals to search with ``ckanls()``: Canada, Ontario, Toronto, Montreal, the United
    Kingdom and Australia. A source with no file of its own (a page, a portal) resolves
    to its address.

    An ArcGIS layer returns at most ``max`` rows to one query (the layer's own limit,
    1000 or 2000 as a rule): ``arcres()`` reports that limit and the layer's row count,
    and a larger layer is read in pages by adding ``&resultOffset=`` to the address.

    Errors: a ``portal``, ``domain``, ``layer`` or ``url`` that is not one ``http://``
    or ``https://`` address (a ``domain`` may be a bare host name); an ``id``, ``q`` or
    ``key`` that is not one non-empty string; a ``pid`` that is not a table number; a
    portal that cannot be reached, does not answer in time or answers with an error; an
    answer that is not what that kind of portal sends; a dataset the portal does not
    have; a ``dest`` that is not one file path, or that exists without ``over = TRUE``; a
    ``key`` ``srcls()`` does not list.

    **Other languages**

    The function is in the command line (``crimlab ckanres ...``) and in the Python, Go,
    Rust, Java and JavaScript bindings, by the same name and arguments. There the
    request it makes and the reading of each answer are the package's C++ code
    (cli/jweb.inc; R keeps its own reading and base R's download functions, and
    reference cases check that both give the same result from the same answers). The
    bytes are moved by each language's standard library (Python ``urllib``, Go
    ``net/http``, Java ``java.net.http``, JavaScript ``fetch()``); the command line and
    the Rust crate fetch over https through noqtis when built with it, else through the
    system's libcurl, loaded when needed, else refuse with "built without HTTPS
    support: install noqtis and rebuild, or pass a saved response" (``crimlab -V`` names
    the transport). Each also runs from saved answers (``crimlab -r FILE``, the argument
    ``resp``) and from a fetch function of the caller's. Each sends the User-Agent
    ``crimlab/<version> (+https://crimlab.dev)`` and no other header of its own,
    verifies certificates and host names, follows redirects only to the same host and
    never from https to http, and keeps nothing but what R keeps. noqtis speaks TLS 1.3
    only: until it speaks TLS 1.2 its transport cannot reach the hosts that offer
    nothing newer (Statistics Canada's www150.statcan.gc.ca and the Socrata portals of
    New York City, Chicago and Los Angeles, as of November 2026); libcurl and the
    standard libraries can. R's fetching of a large file in chunks that a later call
    continues is R's alone: elsewhere a file comes in one request, tried again as R
    tries it.

    **Requests**

    Each call makes these HTTP GET requests and nothing else (no key, no cookie, no
    cache): ``ckanres()`` ``<portal>/api/3/action/package_show?id=``; ``ckanls()``
    ``<portal>/api/3/action/package_search?q=&rows=``; ``socres()``
    ``https://<domain>/api/views/<id>.json``; ``arcres()`` ``<layer>?f=json`` and
    ``<layer>/query?where=1=1&returnCountOnly=true&f=json``; ``scres()``
    ``https://www150.statcan.gc.ca/t1/wds/rest/getFullTableDownloadCSV/``
    ``<pid>/<lang>``; ``srcurl()`` the request of its source's kind (none for a page or
    a portal); ``srcget()`` ``url`` itself, written in a new folder beside ``dest``
    that only the user can open and renamed to ``dest`` only when complete. A metadata
    request waits at most 60 seconds. When a portal is unreachable, slow or answers
    with an error or with something that is not its JSON, the call stops with an error
    naming the host; nothing is returned and no file is left at ``dest``. ``srcls()``
    makes no request.

    **Large files and poor connections**

    ``srcget()`` tries a failed request again and fetches a large file in chunks that a
    later call continues; see this section of ``odtab()``.

    **References**

    Wilkinson, M. D., Dumontier, M., Aalbersberg, I. J., Appleton, G., et al. (2016).
    The FAIR Guiding Principles for scientific data management and stewardship.
    *Scientific Data*, 3, 160018. `https://doi.org/10.1038/sdata.2016.18
    <https://doi.org/10.1038/sdata.2016.18>`__

    CKAN Association. *CKAN API guide*. `https://docs.ckan.org/en/latest/api/
    <https://docs.ckan.org/en/latest/api/>`__

    Tyler Technologies. *Socrata Open Data API: API endpoints*.
    `https://dev.socrata.com/docs/endpoints <https://dev.socrata.com/docs/endpoints>`__

    Esri. *ArcGIS REST APIs*. `https://developers.arcgis.com/rest/
    <https://developers.arcgis.com/rest/>`__

    Statistics Canada. *Web Data Service (WDS) user guide*.
    `https://www.statcan.gc.ca/en/developers/wds/user-guide
    <https://www.statcan.gc.ca/en/developers/wds/user-guide>`__

    Eurostat. *Web services: access to the data by API (SDMX 2.1)*.
    `https://ec.europa.eu/eurostat/web/main/data/web-services
    <https://ec.europa.eu/eurostat/web/main/data/web-services>`__

    .. rdoc end

    """
    return run("socres", {"domain": domain, "id": id}, fetch, resp)


def arcres(layer: Any, fetch: Optional[Fetch] = None, resp: Optional[list] = None) -> Any:
    """An ArcGIS feature layer: R's ``arcres()``.


    .. rdoc begin

    Parameters
    ----------
    layer
        The address of an ArcGIS feature layer, ending in its number
        (``.../FeatureServer/0``).

    Returns
    -------
    ``ckanres()`` a data frame with a row per file: ``name``, ``format``, ``url`` and
    ``modified`` (character, as the portal writes them; ``modified`` is the
    last-modified time, else the creation time, as text) and ``bytes`` (numeric; ``NA``
    where the portal does not say). ``ckanls()`` a data frame with a row per dataset:
    ``id`` and ``title`` (character), ``files`` (integer, their number) and ``licence``
    (character, the portal's licence title). ``socres()`` and ``arcres()`` a list:
    ``name`` (character), ``url`` (the CSV export, or the GeoJSON query of every row
    and field), ``columns`` (character, their names), ``updated`` (a ``POSIXct``, or
    ``NA``), and for a layer ``rows`` and ``max`` (numeric: the row count and the most
    rows one query returns). ``srcget()``, invisibly, a list: ``path`` (character),
    ``bytes`` (numeric, file size), ``sha256`` (character, 64 hexadecimal digits) and
    ``url``. ``scres()`` the address of the table's zipped CSV file (one string).
    ``srcls()`` a data frame: ``key``, ``publisher``, ``what``, ``kind`` (``"ckan"``,
    ``"socrata"``, ``"arcgis"``, ``"statcan"``, ``"url"`` or ``"page"``), ``portal``
    and ``id``. ``srcurl()`` one address: for a CKAN dataset the first CSV file's (else
    the first file's), for a page or a portal its own. Without the internet, or when
    the publisher does not answer, a message saying why and an invisible ``NULL`` (no
    error).

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    Nothing is cached and nothing about a dataset is fixed in the package: a file the
    publisher has replaced is the one found. The files are the publisher's, under the
    licence the publisher states on its portal (``ckanls()`` gives it for a CKAN
    dataset); read it before redistributing a file. As stated by the publishers in
    November 2026: the City of Toronto's datasets are under the Open Government Licence - Toronto, Ontario's under the Open Government Licence - Ontario, Montreal's under
    Creative Commons Attribution 4.0, Statistics Canada's under the Statistics Canada
    Open Licence, the United Kingdom's police data under the Open Government Licence
    v3.0 and the Los Angeles crime data under the Creative Commons CC0 1.0 public
    domain dedication; the Chicago data refer to the City of Chicago's terms of use,
    and the New York City datasets name no licence in their metadata (see the portal's
    terms). A licence can change: the portal's statement is the one that applies.

    The sources of ``srcls()``. In Canada: the Toronto Police Service's public safety
    data (ArcGIS layers: major crime indicators, homicides, shootings, neighbourhood
    crime rates, race-based data on use of force and on arrests and strip searches,
    Mental Health Act apprehensions), the City of Toronto's police annual statistical
    report and Montreal's criminal acts (CKAN), Ontario's data on people in custody
    (the Jahn settlement data), on use of force in correctional institutions and on
    people under correctional supervision (CKAN), Statistics Canada's tables of
    police-reported crime, the crime severity index, homicide, hate crime, adult
    criminal courts and correctional services, the director's reports of Ontario's
    Special Investigations Unit (one page each: ``ovrget()``) and the Vancouver Police
    Department's crime data, which is behind a form that accepts its terms. In the
    United States: the police departments of New York City, Chicago and Los Angeles
    (Socrata), the Crime Data Explorer of the Federal Bureau of Investigation and the
    National Crime Victimization Survey (pages). Elsewhere: the latest archive of the
    United Kingdom's street-level crime, outcomes and stop and search (over a
    gigabyte), Eurostat's police-recorded offences, and the open datasets of the New
    South Wales Bureau of Crime Statistics and Research (a page). The last rows are
    portals to search with ``ckanls()``: Canada, Ontario, Toronto, Montreal, the United
    Kingdom and Australia. A source with no file of its own (a page, a portal) resolves
    to its address.

    An ArcGIS layer returns at most ``max`` rows to one query (the layer's own limit,
    1000 or 2000 as a rule): ``arcres()`` reports that limit and the layer's row count,
    and a larger layer is read in pages by adding ``&resultOffset=`` to the address.

    Errors: a ``portal``, ``domain``, ``layer`` or ``url`` that is not one ``http://``
    or ``https://`` address (a ``domain`` may be a bare host name); an ``id``, ``q`` or
    ``key`` that is not one non-empty string; a ``pid`` that is not a table number; a
    portal that cannot be reached, does not answer in time or answers with an error; an
    answer that is not what that kind of portal sends; a dataset the portal does not
    have; a ``dest`` that is not one file path, or that exists without ``over = TRUE``; a
    ``key`` ``srcls()`` does not list.

    **Other languages**

    The function is in the command line (``crimlab ckanres ...``) and in the Python, Go,
    Rust, Java and JavaScript bindings, by the same name and arguments. There the
    request it makes and the reading of each answer are the package's C++ code
    (cli/jweb.inc; R keeps its own reading and base R's download functions, and
    reference cases check that both give the same result from the same answers). The
    bytes are moved by each language's standard library (Python ``urllib``, Go
    ``net/http``, Java ``java.net.http``, JavaScript ``fetch()``); the command line and
    the Rust crate fetch over https through noqtis when built with it, else through the
    system's libcurl, loaded when needed, else refuse with "built without HTTPS
    support: install noqtis and rebuild, or pass a saved response" (``crimlab -V`` names
    the transport). Each also runs from saved answers (``crimlab -r FILE``, the argument
    ``resp``) and from a fetch function of the caller's. Each sends the User-Agent
    ``crimlab/<version> (+https://crimlab.dev)`` and no other header of its own,
    verifies certificates and host names, follows redirects only to the same host and
    never from https to http, and keeps nothing but what R keeps. noqtis speaks TLS 1.3
    only: until it speaks TLS 1.2 its transport cannot reach the hosts that offer
    nothing newer (Statistics Canada's www150.statcan.gc.ca and the Socrata portals of
    New York City, Chicago and Los Angeles, as of November 2026); libcurl and the
    standard libraries can. R's fetching of a large file in chunks that a later call
    continues is R's alone: elsewhere a file comes in one request, tried again as R
    tries it.

    **Requests**

    Each call makes these HTTP GET requests and nothing else (no key, no cookie, no
    cache): ``ckanres()`` ``<portal>/api/3/action/package_show?id=``; ``ckanls()``
    ``<portal>/api/3/action/package_search?q=&rows=``; ``socres()``
    ``https://<domain>/api/views/<id>.json``; ``arcres()`` ``<layer>?f=json`` and
    ``<layer>/query?where=1=1&returnCountOnly=true&f=json``; ``scres()``
    ``https://www150.statcan.gc.ca/t1/wds/rest/getFullTableDownloadCSV/``
    ``<pid>/<lang>``; ``srcurl()`` the request of its source's kind (none for a page or
    a portal); ``srcget()`` ``url`` itself, written in a new folder beside ``dest``
    that only the user can open and renamed to ``dest`` only when complete. A metadata
    request waits at most 60 seconds. When a portal is unreachable, slow or answers
    with an error or with something that is not its JSON, the call stops with an error
    naming the host; nothing is returned and no file is left at ``dest``. ``srcls()``
    makes no request.

    **Large files and poor connections**

    ``srcget()`` tries a failed request again and fetches a large file in chunks that a
    later call continues; see this section of ``odtab()``.

    **References**

    Wilkinson, M. D., Dumontier, M., Aalbersberg, I. J., Appleton, G., et al. (2016).
    The FAIR Guiding Principles for scientific data management and stewardship.
    *Scientific Data*, 3, 160018. `https://doi.org/10.1038/sdata.2016.18
    <https://doi.org/10.1038/sdata.2016.18>`__

    CKAN Association. *CKAN API guide*. `https://docs.ckan.org/en/latest/api/
    <https://docs.ckan.org/en/latest/api/>`__

    Tyler Technologies. *Socrata Open Data API: API endpoints*.
    `https://dev.socrata.com/docs/endpoints <https://dev.socrata.com/docs/endpoints>`__

    Esri. *ArcGIS REST APIs*. `https://developers.arcgis.com/rest/
    <https://developers.arcgis.com/rest/>`__

    Statistics Canada. *Web Data Service (WDS) user guide*.
    `https://www.statcan.gc.ca/en/developers/wds/user-guide
    <https://www.statcan.gc.ca/en/developers/wds/user-guide>`__

    Eurostat. *Web services: access to the data by API (SDMX 2.1)*.
    `https://ec.europa.eu/eurostat/web/main/data/web-services
    <https://ec.europa.eu/eurostat/web/main/data/web-services>`__

    .. rdoc end

    """
    return run("arcres", {"layer": layer}, fetch, resp)


def scres(pid: Any, lang: Any = None, fetch: Optional[Fetch] = None, resp: Optional[list] = None) -> Any:
    """The address of a Statistics Canada table: R's ``scres()``.


    .. rdoc begin

    Parameters
    ----------
    pid
        The number of a Statistics Canada table: eight digits, with or without the
        hyphens of ``"35-10-0177-01"`` (the last two digits, the view, are not part of
        it).
    lang
        ``"en"`` (the default) or ``"fr"``: the language of the file.

    Returns
    -------
    ``ckanres()`` a data frame with a row per file: ``name``, ``format``, ``url`` and
    ``modified`` (character, as the portal writes them; ``modified`` is the
    last-modified time, else the creation time, as text) and ``bytes`` (numeric; ``NA``
    where the portal does not say). ``ckanls()`` a data frame with a row per dataset:
    ``id`` and ``title`` (character), ``files`` (integer, their number) and ``licence``
    (character, the portal's licence title). ``socres()`` and ``arcres()`` a list:
    ``name`` (character), ``url`` (the CSV export, or the GeoJSON query of every row
    and field), ``columns`` (character, their names), ``updated`` (a ``POSIXct``, or
    ``NA``), and for a layer ``rows`` and ``max`` (numeric: the row count and the most
    rows one query returns). ``srcget()``, invisibly, a list: ``path`` (character),
    ``bytes`` (numeric, file size), ``sha256`` (character, 64 hexadecimal digits) and
    ``url``. ``scres()`` the address of the table's zipped CSV file (one string).
    ``srcls()`` a data frame: ``key``, ``publisher``, ``what``, ``kind`` (``"ckan"``,
    ``"socrata"``, ``"arcgis"``, ``"statcan"``, ``"url"`` or ``"page"``), ``portal``
    and ``id``. ``srcurl()`` one address: for a CKAN dataset the first CSV file's (else
    the first file's), for a page or a portal its own. Without the internet, or when
    the publisher does not answer, a message saying why and an invisible ``NULL`` (no
    error).

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    Nothing is cached and nothing about a dataset is fixed in the package: a file the
    publisher has replaced is the one found. The files are the publisher's, under the
    licence the publisher states on its portal (``ckanls()`` gives it for a CKAN
    dataset); read it before redistributing a file. As stated by the publishers in
    November 2026: the City of Toronto's datasets are under the Open Government Licence - Toronto, Ontario's under the Open Government Licence - Ontario, Montreal's under
    Creative Commons Attribution 4.0, Statistics Canada's under the Statistics Canada
    Open Licence, the United Kingdom's police data under the Open Government Licence
    v3.0 and the Los Angeles crime data under the Creative Commons CC0 1.0 public
    domain dedication; the Chicago data refer to the City of Chicago's terms of use,
    and the New York City datasets name no licence in their metadata (see the portal's
    terms). A licence can change: the portal's statement is the one that applies.

    The sources of ``srcls()``. In Canada: the Toronto Police Service's public safety
    data (ArcGIS layers: major crime indicators, homicides, shootings, neighbourhood
    crime rates, race-based data on use of force and on arrests and strip searches,
    Mental Health Act apprehensions), the City of Toronto's police annual statistical
    report and Montreal's criminal acts (CKAN), Ontario's data on people in custody
    (the Jahn settlement data), on use of force in correctional institutions and on
    people under correctional supervision (CKAN), Statistics Canada's tables of
    police-reported crime, the crime severity index, homicide, hate crime, adult
    criminal courts and correctional services, the director's reports of Ontario's
    Special Investigations Unit (one page each: ``ovrget()``) and the Vancouver Police
    Department's crime data, which is behind a form that accepts its terms. In the
    United States: the police departments of New York City, Chicago and Los Angeles
    (Socrata), the Crime Data Explorer of the Federal Bureau of Investigation and the
    National Crime Victimization Survey (pages). Elsewhere: the latest archive of the
    United Kingdom's street-level crime, outcomes and stop and search (over a
    gigabyte), Eurostat's police-recorded offences, and the open datasets of the New
    South Wales Bureau of Crime Statistics and Research (a page). The last rows are
    portals to search with ``ckanls()``: Canada, Ontario, Toronto, Montreal, the United
    Kingdom and Australia. A source with no file of its own (a page, a portal) resolves
    to its address.

    An ArcGIS layer returns at most ``max`` rows to one query (the layer's own limit,
    1000 or 2000 as a rule): ``arcres()`` reports that limit and the layer's row count,
    and a larger layer is read in pages by adding ``&resultOffset=`` to the address.

    Errors: a ``portal``, ``domain``, ``layer`` or ``url`` that is not one ``http://``
    or ``https://`` address (a ``domain`` may be a bare host name); an ``id``, ``q`` or
    ``key`` that is not one non-empty string; a ``pid`` that is not a table number; a
    portal that cannot be reached, does not answer in time or answers with an error; an
    answer that is not what that kind of portal sends; a dataset the portal does not
    have; a ``dest`` that is not one file path, or that exists without ``over = TRUE``; a
    ``key`` ``srcls()`` does not list.

    **Other languages**

    The function is in the command line (``crimlab ckanres ...``) and in the Python, Go,
    Rust, Java and JavaScript bindings, by the same name and arguments. There the
    request it makes and the reading of each answer are the package's C++ code
    (cli/jweb.inc; R keeps its own reading and base R's download functions, and
    reference cases check that both give the same result from the same answers). The
    bytes are moved by each language's standard library (Python ``urllib``, Go
    ``net/http``, Java ``java.net.http``, JavaScript ``fetch()``); the command line and
    the Rust crate fetch over https through noqtis when built with it, else through the
    system's libcurl, loaded when needed, else refuse with "built without HTTPS
    support: install noqtis and rebuild, or pass a saved response" (``crimlab -V`` names
    the transport). Each also runs from saved answers (``crimlab -r FILE``, the argument
    ``resp``) and from a fetch function of the caller's. Each sends the User-Agent
    ``crimlab/<version> (+https://crimlab.dev)`` and no other header of its own,
    verifies certificates and host names, follows redirects only to the same host and
    never from https to http, and keeps nothing but what R keeps. noqtis speaks TLS 1.3
    only: until it speaks TLS 1.2 its transport cannot reach the hosts that offer
    nothing newer (Statistics Canada's www150.statcan.gc.ca and the Socrata portals of
    New York City, Chicago and Los Angeles, as of November 2026); libcurl and the
    standard libraries can. R's fetching of a large file in chunks that a later call
    continues is R's alone: elsewhere a file comes in one request, tried again as R
    tries it.

    **Requests**

    Each call makes these HTTP GET requests and nothing else (no key, no cookie, no
    cache): ``ckanres()`` ``<portal>/api/3/action/package_show?id=``; ``ckanls()``
    ``<portal>/api/3/action/package_search?q=&rows=``; ``socres()``
    ``https://<domain>/api/views/<id>.json``; ``arcres()`` ``<layer>?f=json`` and
    ``<layer>/query?where=1=1&returnCountOnly=true&f=json``; ``scres()``
    ``https://www150.statcan.gc.ca/t1/wds/rest/getFullTableDownloadCSV/``
    ``<pid>/<lang>``; ``srcurl()`` the request of its source's kind (none for a page or
    a portal); ``srcget()`` ``url`` itself, written in a new folder beside ``dest``
    that only the user can open and renamed to ``dest`` only when complete. A metadata
    request waits at most 60 seconds. When a portal is unreachable, slow or answers
    with an error or with something that is not its JSON, the call stops with an error
    naming the host; nothing is returned and no file is left at ``dest``. ``srcls()``
    makes no request.

    **Large files and poor connections**

    ``srcget()`` tries a failed request again and fetches a large file in chunks that a
    later call continues; see this section of ``odtab()``.

    **References**

    Wilkinson, M. D., Dumontier, M., Aalbersberg, I. J., Appleton, G., et al. (2016).
    The FAIR Guiding Principles for scientific data management and stewardship.
    *Scientific Data*, 3, 160018. `https://doi.org/10.1038/sdata.2016.18
    <https://doi.org/10.1038/sdata.2016.18>`__

    CKAN Association. *CKAN API guide*. `https://docs.ckan.org/en/latest/api/
    <https://docs.ckan.org/en/latest/api/>`__

    Tyler Technologies. *Socrata Open Data API: API endpoints*.
    `https://dev.socrata.com/docs/endpoints <https://dev.socrata.com/docs/endpoints>`__

    Esri. *ArcGIS REST APIs*. `https://developers.arcgis.com/rest/
    <https://developers.arcgis.com/rest/>`__

    Statistics Canada. *Web Data Service (WDS) user guide*.
    `https://www.statcan.gc.ca/en/developers/wds/user-guide
    <https://www.statcan.gc.ca/en/developers/wds/user-guide>`__

    Eurostat. *Web services: access to the data by API (SDMX 2.1)*.
    `https://ec.europa.eu/eurostat/web/main/data/web-services
    <https://ec.europa.eu/eurostat/web/main/data/web-services>`__

    .. rdoc end

    """
    return run("scres", {"pid": pid, "lang": lang}, fetch, resp)


def srcls() -> Any:
    """The sources the package knows by key: R's ``srcls()``.


    .. rdoc begin

    Returns
    -------
    ``ckanres()`` a data frame with a row per file: ``name``, ``format``, ``url`` and
    ``modified`` (character, as the portal writes them; ``modified`` is the
    last-modified time, else the creation time, as text) and ``bytes`` (numeric; ``NA``
    where the portal does not say). ``ckanls()`` a data frame with a row per dataset:
    ``id`` and ``title`` (character), ``files`` (integer, their number) and ``licence``
    (character, the portal's licence title). ``socres()`` and ``arcres()`` a list:
    ``name`` (character), ``url`` (the CSV export, or the GeoJSON query of every row
    and field), ``columns`` (character, their names), ``updated`` (a ``POSIXct``, or
    ``NA``), and for a layer ``rows`` and ``max`` (numeric: the row count and the most
    rows one query returns). ``srcget()``, invisibly, a list: ``path`` (character),
    ``bytes`` (numeric, file size), ``sha256`` (character, 64 hexadecimal digits) and
    ``url``. ``scres()`` the address of the table's zipped CSV file (one string).
    ``srcls()`` a data frame: ``key``, ``publisher``, ``what``, ``kind`` (``"ckan"``,
    ``"socrata"``, ``"arcgis"``, ``"statcan"``, ``"url"`` or ``"page"``), ``portal``
    and ``id``. ``srcurl()`` one address: for a CKAN dataset the first CSV file's (else
    the first file's), for a page or a portal its own. Without the internet, or when
    the publisher does not answer, a message saying why and an invisible ``NULL`` (no
    error).

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    Nothing is cached and nothing about a dataset is fixed in the package: a file the
    publisher has replaced is the one found. The files are the publisher's, under the
    licence the publisher states on its portal (``ckanls()`` gives it for a CKAN
    dataset); read it before redistributing a file. As stated by the publishers in
    November 2026: the City of Toronto's datasets are under the Open Government Licence - Toronto, Ontario's under the Open Government Licence - Ontario, Montreal's under
    Creative Commons Attribution 4.0, Statistics Canada's under the Statistics Canada
    Open Licence, the United Kingdom's police data under the Open Government Licence
    v3.0 and the Los Angeles crime data under the Creative Commons CC0 1.0 public
    domain dedication; the Chicago data refer to the City of Chicago's terms of use,
    and the New York City datasets name no licence in their metadata (see the portal's
    terms). A licence can change: the portal's statement is the one that applies.

    The sources of ``srcls()``. In Canada: the Toronto Police Service's public safety
    data (ArcGIS layers: major crime indicators, homicides, shootings, neighbourhood
    crime rates, race-based data on use of force and on arrests and strip searches,
    Mental Health Act apprehensions), the City of Toronto's police annual statistical
    report and Montreal's criminal acts (CKAN), Ontario's data on people in custody
    (the Jahn settlement data), on use of force in correctional institutions and on
    people under correctional supervision (CKAN), Statistics Canada's tables of
    police-reported crime, the crime severity index, homicide, hate crime, adult
    criminal courts and correctional services, the director's reports of Ontario's
    Special Investigations Unit (one page each: ``ovrget()``) and the Vancouver Police
    Department's crime data, which is behind a form that accepts its terms. In the
    United States: the police departments of New York City, Chicago and Los Angeles
    (Socrata), the Crime Data Explorer of the Federal Bureau of Investigation and the
    National Crime Victimization Survey (pages). Elsewhere: the latest archive of the
    United Kingdom's street-level crime, outcomes and stop and search (over a
    gigabyte), Eurostat's police-recorded offences, and the open datasets of the New
    South Wales Bureau of Crime Statistics and Research (a page). The last rows are
    portals to search with ``ckanls()``: Canada, Ontario, Toronto, Montreal, the United
    Kingdom and Australia. A source with no file of its own (a page, a portal) resolves
    to its address.

    An ArcGIS layer returns at most ``max`` rows to one query (the layer's own limit,
    1000 or 2000 as a rule): ``arcres()`` reports that limit and the layer's row count,
    and a larger layer is read in pages by adding ``&resultOffset=`` to the address.

    Errors: a ``portal``, ``domain``, ``layer`` or ``url`` that is not one ``http://``
    or ``https://`` address (a ``domain`` may be a bare host name); an ``id``, ``q`` or
    ``key`` that is not one non-empty string; a ``pid`` that is not a table number; a
    portal that cannot be reached, does not answer in time or answers with an error; an
    answer that is not what that kind of portal sends; a dataset the portal does not
    have; a ``dest`` that is not one file path, or that exists without ``over = TRUE``; a
    ``key`` ``srcls()`` does not list.

    **Other languages**

    The function is in the command line (``crimlab ckanres ...``) and in the Python, Go,
    Rust, Java and JavaScript bindings, by the same name and arguments. There the
    request it makes and the reading of each answer are the package's C++ code
    (cli/jweb.inc; R keeps its own reading and base R's download functions, and
    reference cases check that both give the same result from the same answers). The
    bytes are moved by each language's standard library (Python ``urllib``, Go
    ``net/http``, Java ``java.net.http``, JavaScript ``fetch()``); the command line and
    the Rust crate fetch over https through noqtis when built with it, else through the
    system's libcurl, loaded when needed, else refuse with "built without HTTPS
    support: install noqtis and rebuild, or pass a saved response" (``crimlab -V`` names
    the transport). Each also runs from saved answers (``crimlab -r FILE``, the argument
    ``resp``) and from a fetch function of the caller's. Each sends the User-Agent
    ``crimlab/<version> (+https://crimlab.dev)`` and no other header of its own,
    verifies certificates and host names, follows redirects only to the same host and
    never from https to http, and keeps nothing but what R keeps. noqtis speaks TLS 1.3
    only: until it speaks TLS 1.2 its transport cannot reach the hosts that offer
    nothing newer (Statistics Canada's www150.statcan.gc.ca and the Socrata portals of
    New York City, Chicago and Los Angeles, as of November 2026); libcurl and the
    standard libraries can. R's fetching of a large file in chunks that a later call
    continues is R's alone: elsewhere a file comes in one request, tried again as R
    tries it.

    **Requests**

    Each call makes these HTTP GET requests and nothing else (no key, no cookie, no
    cache): ``ckanres()`` ``<portal>/api/3/action/package_show?id=``; ``ckanls()``
    ``<portal>/api/3/action/package_search?q=&rows=``; ``socres()``
    ``https://<domain>/api/views/<id>.json``; ``arcres()`` ``<layer>?f=json`` and
    ``<layer>/query?where=1=1&returnCountOnly=true&f=json``; ``scres()``
    ``https://www150.statcan.gc.ca/t1/wds/rest/getFullTableDownloadCSV/``
    ``<pid>/<lang>``; ``srcurl()`` the request of its source's kind (none for a page or
    a portal); ``srcget()`` ``url`` itself, written in a new folder beside ``dest``
    that only the user can open and renamed to ``dest`` only when complete. A metadata
    request waits at most 60 seconds. When a portal is unreachable, slow or answers
    with an error or with something that is not its JSON, the call stops with an error
    naming the host; nothing is returned and no file is left at ``dest``. ``srcls()``
    makes no request.

    **Large files and poor connections**

    ``srcget()`` tries a failed request again and fetches a large file in chunks that a
    later call continues; see this section of ``odtab()``.

    **References**

    Wilkinson, M. D., Dumontier, M., Aalbersberg, I. J., Appleton, G., et al. (2016).
    The FAIR Guiding Principles for scientific data management and stewardship.
    *Scientific Data*, 3, 160018. `https://doi.org/10.1038/sdata.2016.18
    <https://doi.org/10.1038/sdata.2016.18>`__

    CKAN Association. *CKAN API guide*. `https://docs.ckan.org/en/latest/api/
    <https://docs.ckan.org/en/latest/api/>`__

    Tyler Technologies. *Socrata Open Data API: API endpoints*.
    `https://dev.socrata.com/docs/endpoints <https://dev.socrata.com/docs/endpoints>`__

    Esri. *ArcGIS REST APIs*. `https://developers.arcgis.com/rest/
    <https://developers.arcgis.com/rest/>`__

    Statistics Canada. *Web Data Service (WDS) user guide*.
    `https://www.statcan.gc.ca/en/developers/wds/user-guide
    <https://www.statcan.gc.ca/en/developers/wds/user-guide>`__

    Eurostat. *Web services: access to the data by API (SDMX 2.1)*.
    `https://ec.europa.eu/eurostat/web/main/data/web-services
    <https://ec.europa.eu/eurostat/web/main/data/web-services>`__

    .. rdoc end

    """
    return run("srcls", {})


def srcurl(key: Any, fetch: Optional[Fetch] = None, resp: Optional[list] = None) -> Any:
    """The address of a source of ``srcls()``: R's ``srcurl()``.


    .. rdoc begin

    Parameters
    ----------
    key
        A source's key, as ``srcls()`` lists it.

    Returns
    -------
    ``ckanres()`` a data frame with a row per file: ``name``, ``format``, ``url`` and
    ``modified`` (character, as the portal writes them; ``modified`` is the
    last-modified time, else the creation time, as text) and ``bytes`` (numeric; ``NA``
    where the portal does not say). ``ckanls()`` a data frame with a row per dataset:
    ``id`` and ``title`` (character), ``files`` (integer, their number) and ``licence``
    (character, the portal's licence title). ``socres()`` and ``arcres()`` a list:
    ``name`` (character), ``url`` (the CSV export, or the GeoJSON query of every row
    and field), ``columns`` (character, their names), ``updated`` (a ``POSIXct``, or
    ``NA``), and for a layer ``rows`` and ``max`` (numeric: the row count and the most
    rows one query returns). ``srcget()``, invisibly, a list: ``path`` (character),
    ``bytes`` (numeric, file size), ``sha256`` (character, 64 hexadecimal digits) and
    ``url``. ``scres()`` the address of the table's zipped CSV file (one string).
    ``srcls()`` a data frame: ``key``, ``publisher``, ``what``, ``kind`` (``"ckan"``,
    ``"socrata"``, ``"arcgis"``, ``"statcan"``, ``"url"`` or ``"page"``), ``portal``
    and ``id``. ``srcurl()`` one address: for a CKAN dataset the first CSV file's (else
    the first file's), for a page or a portal its own. Without the internet, or when
    the publisher does not answer, a message saying why and an invisible ``NULL`` (no
    error).

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    Nothing is cached and nothing about a dataset is fixed in the package: a file the
    publisher has replaced is the one found. The files are the publisher's, under the
    licence the publisher states on its portal (``ckanls()`` gives it for a CKAN
    dataset); read it before redistributing a file. As stated by the publishers in
    November 2026: the City of Toronto's datasets are under the Open Government Licence - Toronto, Ontario's under the Open Government Licence - Ontario, Montreal's under
    Creative Commons Attribution 4.0, Statistics Canada's under the Statistics Canada
    Open Licence, the United Kingdom's police data under the Open Government Licence
    v3.0 and the Los Angeles crime data under the Creative Commons CC0 1.0 public
    domain dedication; the Chicago data refer to the City of Chicago's terms of use,
    and the New York City datasets name no licence in their metadata (see the portal's
    terms). A licence can change: the portal's statement is the one that applies.

    The sources of ``srcls()``. In Canada: the Toronto Police Service's public safety
    data (ArcGIS layers: major crime indicators, homicides, shootings, neighbourhood
    crime rates, race-based data on use of force and on arrests and strip searches,
    Mental Health Act apprehensions), the City of Toronto's police annual statistical
    report and Montreal's criminal acts (CKAN), Ontario's data on people in custody
    (the Jahn settlement data), on use of force in correctional institutions and on
    people under correctional supervision (CKAN), Statistics Canada's tables of
    police-reported crime, the crime severity index, homicide, hate crime, adult
    criminal courts and correctional services, the director's reports of Ontario's
    Special Investigations Unit (one page each: ``ovrget()``) and the Vancouver Police
    Department's crime data, which is behind a form that accepts its terms. In the
    United States: the police departments of New York City, Chicago and Los Angeles
    (Socrata), the Crime Data Explorer of the Federal Bureau of Investigation and the
    National Crime Victimization Survey (pages). Elsewhere: the latest archive of the
    United Kingdom's street-level crime, outcomes and stop and search (over a
    gigabyte), Eurostat's police-recorded offences, and the open datasets of the New
    South Wales Bureau of Crime Statistics and Research (a page). The last rows are
    portals to search with ``ckanls()``: Canada, Ontario, Toronto, Montreal, the United
    Kingdom and Australia. A source with no file of its own (a page, a portal) resolves
    to its address.

    An ArcGIS layer returns at most ``max`` rows to one query (the layer's own limit,
    1000 or 2000 as a rule): ``arcres()`` reports that limit and the layer's row count,
    and a larger layer is read in pages by adding ``&resultOffset=`` to the address.

    Errors: a ``portal``, ``domain``, ``layer`` or ``url`` that is not one ``http://``
    or ``https://`` address (a ``domain`` may be a bare host name); an ``id``, ``q`` or
    ``key`` that is not one non-empty string; a ``pid`` that is not a table number; a
    portal that cannot be reached, does not answer in time or answers with an error; an
    answer that is not what that kind of portal sends; a dataset the portal does not
    have; a ``dest`` that is not one file path, or that exists without ``over = TRUE``; a
    ``key`` ``srcls()`` does not list.

    **Other languages**

    The function is in the command line (``crimlab ckanres ...``) and in the Python, Go,
    Rust, Java and JavaScript bindings, by the same name and arguments. There the
    request it makes and the reading of each answer are the package's C++ code
    (cli/jweb.inc; R keeps its own reading and base R's download functions, and
    reference cases check that both give the same result from the same answers). The
    bytes are moved by each language's standard library (Python ``urllib``, Go
    ``net/http``, Java ``java.net.http``, JavaScript ``fetch()``); the command line and
    the Rust crate fetch over https through noqtis when built with it, else through the
    system's libcurl, loaded when needed, else refuse with "built without HTTPS
    support: install noqtis and rebuild, or pass a saved response" (``crimlab -V`` names
    the transport). Each also runs from saved answers (``crimlab -r FILE``, the argument
    ``resp``) and from a fetch function of the caller's. Each sends the User-Agent
    ``crimlab/<version> (+https://crimlab.dev)`` and no other header of its own,
    verifies certificates and host names, follows redirects only to the same host and
    never from https to http, and keeps nothing but what R keeps. noqtis speaks TLS 1.3
    only: until it speaks TLS 1.2 its transport cannot reach the hosts that offer
    nothing newer (Statistics Canada's www150.statcan.gc.ca and the Socrata portals of
    New York City, Chicago and Los Angeles, as of November 2026); libcurl and the
    standard libraries can. R's fetching of a large file in chunks that a later call
    continues is R's alone: elsewhere a file comes in one request, tried again as R
    tries it.

    **Requests**

    Each call makes these HTTP GET requests and nothing else (no key, no cookie, no
    cache): ``ckanres()`` ``<portal>/api/3/action/package_show?id=``; ``ckanls()``
    ``<portal>/api/3/action/package_search?q=&rows=``; ``socres()``
    ``https://<domain>/api/views/<id>.json``; ``arcres()`` ``<layer>?f=json`` and
    ``<layer>/query?where=1=1&returnCountOnly=true&f=json``; ``scres()``
    ``https://www150.statcan.gc.ca/t1/wds/rest/getFullTableDownloadCSV/``
    ``<pid>/<lang>``; ``srcurl()`` the request of its source's kind (none for a page or
    a portal); ``srcget()`` ``url`` itself, written in a new folder beside ``dest``
    that only the user can open and renamed to ``dest`` only when complete. A metadata
    request waits at most 60 seconds. When a portal is unreachable, slow or answers
    with an error or with something that is not its JSON, the call stops with an error
    naming the host; nothing is returned and no file is left at ``dest``. ``srcls()``
    makes no request.

    **Large files and poor connections**

    ``srcget()`` tries a failed request again and fetches a large file in chunks that a
    later call continues; see this section of ``odtab()``.

    **References**

    Wilkinson, M. D., Dumontier, M., Aalbersberg, I. J., Appleton, G., et al. (2016).
    The FAIR Guiding Principles for scientific data management and stewardship.
    *Scientific Data*, 3, 160018. `https://doi.org/10.1038/sdata.2016.18
    <https://doi.org/10.1038/sdata.2016.18>`__

    CKAN Association. *CKAN API guide*. `https://docs.ckan.org/en/latest/api/
    <https://docs.ckan.org/en/latest/api/>`__

    Tyler Technologies. *Socrata Open Data API: API endpoints*.
    `https://dev.socrata.com/docs/endpoints <https://dev.socrata.com/docs/endpoints>`__

    Esri. *ArcGIS REST APIs*. `https://developers.arcgis.com/rest/
    <https://developers.arcgis.com/rest/>`__

    Statistics Canada. *Web Data Service (WDS) user guide*.
    `https://www.statcan.gc.ca/en/developers/wds/user-guide
    <https://www.statcan.gc.ca/en/developers/wds/user-guide>`__

    Eurostat. *Web services: access to the data by API (SDMX 2.1)*.
    `https://ec.europa.eu/eurostat/web/main/data/web-services
    <https://ec.europa.eu/eurostat/web/main/data/web-services>`__

    .. rdoc end

    """
    return run("srcurl", {"key": key}, fetch, resp)


def srcget(url: Any, dest: Any, over: Any = None, wait: Any = None, fetch: Optional[Fetch] = None,
           resp: Optional[list] = None) -> Any:
    """An address downloaded to a file, with its size and SHA-256: R's ``srcget()``.


    .. rdoc begin

    Parameters
    ----------
    url
        The address to download.
    dest
        The file to write.
    over
        ``TRUE`` replaces ``dest`` when it exists; ``FALSE`` (default) refuses.
    wait
        The seconds to wait for the file, one positive number (default 600;
        ``getOption("timeout")`` when that is longer).

    Returns
    -------
    ``ckanres()`` a data frame with a row per file: ``name``, ``format``, ``url`` and
    ``modified`` (character, as the portal writes them; ``modified`` is the
    last-modified time, else the creation time, as text) and ``bytes`` (numeric; ``NA``
    where the portal does not say). ``ckanls()`` a data frame with a row per dataset:
    ``id`` and ``title`` (character), ``files`` (integer, their number) and ``licence``
    (character, the portal's licence title). ``socres()`` and ``arcres()`` a list:
    ``name`` (character), ``url`` (the CSV export, or the GeoJSON query of every row
    and field), ``columns`` (character, their names), ``updated`` (a ``POSIXct``, or
    ``NA``), and for a layer ``rows`` and ``max`` (numeric: the row count and the most
    rows one query returns). ``srcget()``, invisibly, a list: ``path`` (character),
    ``bytes`` (numeric, file size), ``sha256`` (character, 64 hexadecimal digits) and
    ``url``. ``scres()`` the address of the table's zipped CSV file (one string).
    ``srcls()`` a data frame: ``key``, ``publisher``, ``what``, ``kind`` (``"ckan"``,
    ``"socrata"``, ``"arcgis"``, ``"statcan"``, ``"url"`` or ``"page"``), ``portal``
    and ``id``. ``srcurl()`` one address: for a CKAN dataset the first CSV file's (else
    the first file's), for a page or a portal its own. Without the internet, or when
    the publisher does not answer, a message saying why and an invisible ``NULL`` (no
    error).

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    Nothing is cached and nothing about a dataset is fixed in the package: a file the
    publisher has replaced is the one found. The files are the publisher's, under the
    licence the publisher states on its portal (``ckanls()`` gives it for a CKAN
    dataset); read it before redistributing a file. As stated by the publishers in
    November 2026: the City of Toronto's datasets are under the Open Government Licence - Toronto, Ontario's under the Open Government Licence - Ontario, Montreal's under
    Creative Commons Attribution 4.0, Statistics Canada's under the Statistics Canada
    Open Licence, the United Kingdom's police data under the Open Government Licence
    v3.0 and the Los Angeles crime data under the Creative Commons CC0 1.0 public
    domain dedication; the Chicago data refer to the City of Chicago's terms of use,
    and the New York City datasets name no licence in their metadata (see the portal's
    terms). A licence can change: the portal's statement is the one that applies.

    The sources of ``srcls()``. In Canada: the Toronto Police Service's public safety
    data (ArcGIS layers: major crime indicators, homicides, shootings, neighbourhood
    crime rates, race-based data on use of force and on arrests and strip searches,
    Mental Health Act apprehensions), the City of Toronto's police annual statistical
    report and Montreal's criminal acts (CKAN), Ontario's data on people in custody
    (the Jahn settlement data), on use of force in correctional institutions and on
    people under correctional supervision (CKAN), Statistics Canada's tables of
    police-reported crime, the crime severity index, homicide, hate crime, adult
    criminal courts and correctional services, the director's reports of Ontario's
    Special Investigations Unit (one page each: ``ovrget()``) and the Vancouver Police
    Department's crime data, which is behind a form that accepts its terms. In the
    United States: the police departments of New York City, Chicago and Los Angeles
    (Socrata), the Crime Data Explorer of the Federal Bureau of Investigation and the
    National Crime Victimization Survey (pages). Elsewhere: the latest archive of the
    United Kingdom's street-level crime, outcomes and stop and search (over a
    gigabyte), Eurostat's police-recorded offences, and the open datasets of the New
    South Wales Bureau of Crime Statistics and Research (a page). The last rows are
    portals to search with ``ckanls()``: Canada, Ontario, Toronto, Montreal, the United
    Kingdom and Australia. A source with no file of its own (a page, a portal) resolves
    to its address.

    An ArcGIS layer returns at most ``max`` rows to one query (the layer's own limit,
    1000 or 2000 as a rule): ``arcres()`` reports that limit and the layer's row count,
    and a larger layer is read in pages by adding ``&resultOffset=`` to the address.

    Errors: a ``portal``, ``domain``, ``layer`` or ``url`` that is not one ``http://``
    or ``https://`` address (a ``domain`` may be a bare host name); an ``id``, ``q`` or
    ``key`` that is not one non-empty string; a ``pid`` that is not a table number; a
    portal that cannot be reached, does not answer in time or answers with an error; an
    answer that is not what that kind of portal sends; a dataset the portal does not
    have; a ``dest`` that is not one file path, or that exists without ``over = TRUE``; a
    ``key`` ``srcls()`` does not list.

    **Other languages**

    The function is in the command line (``crimlab ckanres ...``) and in the Python, Go,
    Rust, Java and JavaScript bindings, by the same name and arguments. There the
    request it makes and the reading of each answer are the package's C++ code
    (cli/jweb.inc; R keeps its own reading and base R's download functions, and
    reference cases check that both give the same result from the same answers). The
    bytes are moved by each language's standard library (Python ``urllib``, Go
    ``net/http``, Java ``java.net.http``, JavaScript ``fetch()``); the command line and
    the Rust crate fetch over https through noqtis when built with it, else through the
    system's libcurl, loaded when needed, else refuse with "built without HTTPS
    support: install noqtis and rebuild, or pass a saved response" (``crimlab -V`` names
    the transport). Each also runs from saved answers (``crimlab -r FILE``, the argument
    ``resp``) and from a fetch function of the caller's. Each sends the User-Agent
    ``crimlab/<version> (+https://crimlab.dev)`` and no other header of its own,
    verifies certificates and host names, follows redirects only to the same host and
    never from https to http, and keeps nothing but what R keeps. noqtis speaks TLS 1.3
    only: until it speaks TLS 1.2 its transport cannot reach the hosts that offer
    nothing newer (Statistics Canada's www150.statcan.gc.ca and the Socrata portals of
    New York City, Chicago and Los Angeles, as of November 2026); libcurl and the
    standard libraries can. R's fetching of a large file in chunks that a later call
    continues is R's alone: elsewhere a file comes in one request, tried again as R
    tries it.

    **Requests**

    Each call makes these HTTP GET requests and nothing else (no key, no cookie, no
    cache): ``ckanres()`` ``<portal>/api/3/action/package_show?id=``; ``ckanls()``
    ``<portal>/api/3/action/package_search?q=&rows=``; ``socres()``
    ``https://<domain>/api/views/<id>.json``; ``arcres()`` ``<layer>?f=json`` and
    ``<layer>/query?where=1=1&returnCountOnly=true&f=json``; ``scres()``
    ``https://www150.statcan.gc.ca/t1/wds/rest/getFullTableDownloadCSV/``
    ``<pid>/<lang>``; ``srcurl()`` the request of its source's kind (none for a page or
    a portal); ``srcget()`` ``url`` itself, written in a new folder beside ``dest``
    that only the user can open and renamed to ``dest`` only when complete. A metadata
    request waits at most 60 seconds. When a portal is unreachable, slow or answers
    with an error or with something that is not its JSON, the call stops with an error
    naming the host; nothing is returned and no file is left at ``dest``. ``srcls()``
    makes no request.

    **Large files and poor connections**

    ``srcget()`` tries a failed request again and fetches a large file in chunks that a
    later call continues; see this section of ``odtab()``.

    **References**

    Wilkinson, M. D., Dumontier, M., Aalbersberg, I. J., Appleton, G., et al. (2016).
    The FAIR Guiding Principles for scientific data management and stewardship.
    *Scientific Data*, 3, 160018. `https://doi.org/10.1038/sdata.2016.18
    <https://doi.org/10.1038/sdata.2016.18>`__

    CKAN Association. *CKAN API guide*. `https://docs.ckan.org/en/latest/api/
    <https://docs.ckan.org/en/latest/api/>`__

    Tyler Technologies. *Socrata Open Data API: API endpoints*.
    `https://dev.socrata.com/docs/endpoints <https://dev.socrata.com/docs/endpoints>`__

    Esri. *ArcGIS REST APIs*. `https://developers.arcgis.com/rest/
    <https://developers.arcgis.com/rest/>`__

    Statistics Canada. *Web Data Service (WDS) user guide*.
    `https://www.statcan.gc.ca/en/developers/wds/user-guide
    <https://www.statcan.gc.ca/en/developers/wds/user-guide>`__

    Eurostat. *Web services: access to the data by API (SDMX 2.1)*.
    `https://ec.europa.eu/eurostat/web/main/data/web-services
    <https://ec.europa.eu/eurostat/web/main/data/web-services>`__

    .. rdoc end

    """
    return run("srcget", {"url": url, "dest": dest, "over": over, "wait": wait}, fetch, resp)


def ovrget(drid: Any, dest: Any, lang: Any = None, over: Any = None, wait: Any = None,
           fetch: Optional[Fetch] = None, resp: Optional[list] = None) -> Any:
    """A director's report of Ontario's Special Investigations Unit: R's ``ovrget()``.


    .. rdoc begin

    Parameters
    ----------
    drid
        The report number: one positive whole number.
    dest
        The file to write.
    lang
        ``"en"`` (the default) or ``"fr"``.
    over
        ``TRUE`` replaces ``dest`` when it exists; ``FALSE`` (default) refuses.
    wait
        The seconds to wait for the page, one positive number (default 120).

    Returns
    -------
    As ``srcget()``: invisibly, a list of ``path``, ``bytes``, ``sha256`` and ``url``.
    Without the internet, or when the publisher does not answer, a message saying why
    and an invisible ``NULL`` (no error).

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    The report number is the ``drid`` in the address of a report's page. The Unit
    publishes each report in English and in French. The request is one GET of
    ``https://www.siu.on.ca/<lang>/directors_report_details.php?drid=`` ``<drid>``,
    through ``srcget()``; the page is saved as served, and nothing checks that it holds
    a report (a number with no report gives whatever page the Unit serves for it). The
    page is the Unit's: its use is governed by the terms stated on the Unit's site; the
    package holds no report. When the site cannot be reached, the call stops with the
    error of ``srcget()`` and leaves no file at ``dest``.

    Errors: ``drid`` not one positive whole number; ``lang`` not ``"en"`` or ``"fr"``;
    those of ``srcget()``.

    **Other languages**

    The function is in the command line (``crimlab ovrget ...``) and in the Python, Go,
    Rust, Java and JavaScript bindings, by the same name and arguments. There the
    request it makes and the reading of each answer are the package's C++ code
    (cli/jweb.inc; R keeps its own reading and base R's download functions, and
    reference cases check that both give the same result from the same answers). The
    bytes are moved by each language's standard library (Python ``urllib``, Go
    ``net/http``, Java ``java.net.http``, JavaScript ``fetch()``); the command line and
    the Rust crate fetch over https through noqtis when built with it, else through the
    system's libcurl, loaded when needed, else refuse with "built without HTTPS
    support: install noqtis and rebuild, or pass a saved response" (``crimlab -V`` names
    the transport). Each also runs from saved answers (``crimlab -r FILE``, the argument
    ``resp``) and from a fetch function of the caller's. Each sends the User-Agent
    ``crimlab/<version> (+https://crimlab.dev)`` and no other header of its own,
    verifies certificates and host names, follows redirects only to the same host and
    never from https to http, and keeps nothing but what R keeps. noqtis speaks TLS 1.3
    only: until it speaks TLS 1.2 its transport cannot reach the hosts that offer
    nothing newer (Statistics Canada's www150.statcan.gc.ca and the Socrata portals of
    New York City, Chicago and Los Angeles, as of November 2026); libcurl and the
    standard libraries can. R's fetching of a large file in chunks that a later call
    continues is R's alone: elsewhere a file comes in one request, tried again as R
    tries it.

    **References**

    Special Investigations Unit Act, 2019, S.O. 2019, c. 1, Sched. 5 (Ontario).

    Special Investigations Unit. *Director's reports*.
    `https://www.siu.on.ca/en/directors_reports.php
    <https://www.siu.on.ca/en/directors_reports.php>`__

    .. rdoc end

    """
    return run("ovrget", {"drid": drid, "dest": dest, "lang": lang, "over": over, "wait": wait}, fetch, resp)


def odls(base: Any = None, fetch: Optional[Fetch] = None, resp: Optional[list] = None) -> Any:
    """The tables of the project's data service: R's ``odls()``.


    .. rdoc begin

    Parameters
    ----------
    base
        The address of the service, or of a mirror of it (a folder holding
        ``manifest.json`` and ``<db>/<table>.csv.gz``, which may be a ``file://``
        address). The default is ``getOption("crimlab.data")``, or the project's
        service when that is not set.

    Returns
    -------
    ``odls()`` a data frame with a row per table: ``key`` (character), ``rows``
    (numeric, as the manifest lists it), ``bytes`` (numeric, of the gzip file; ``NA``
    where the manifest does not say), ``sha256`` (character, 64 lower-case hexadecimal
    digits; ``NA`` for a table that cannot be checked) and ``columns``, a list of
    character vectors of the column names. ``odtab()`` the table as a data frame, its
    columns character, integer or double as described above, in the file's order (or in
    the order of ``cols``). The table carries the record of what was read as the
    attribute ``"prov"``: the address, size and SHA-256 of the file, the reader and its
    version, the columns and the rows (``custseal()`` uses it). Without the internet,
    or when the publisher does not answer, a message saying why and an invisible
    ``NULL`` (no error).

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    A downloaded file is used only when its SHA-256 is the one the manifest lists. When
    it is not, the manifest is read once more (the table may have been replaced between
    the two requests) and, if the file still does not match, it is deleted and
    ``odtab()`` stops. A table the manifest lists without a SHA-256 cannot be checked
    and is not loaded.

    Tables are kept in ``tools::R_user_dir("crimlab",`` ``"cache")``. A kept file is
    used again only while its SHA-256 is the one the manifest lists now; otherwise, or
    with ``refresh = TRUE``, the table is downloaded again. On POSIX, the cache folder is
    held open while a table is read or written, so replacing its name does not redirect
    that work. The bytes kept are the bytes whose SHA-256 was checked. Windows uses the
    previous path-based handling, without that protection against path swaps.

    The file is read as CSV (RFC 4180): fields separated by commas, a field in double
    quotes may hold commas, line breaks and doubled quotes, lines end in LF or CRLF, a
    byte order mark is skipped. A blank line is a row of a table of one column (its
    value missing), and is skipped in a wider table, as ``read.csv()`` skips it. Bytes
    that are not valid UTF-8 are kept as text, each written ``<xx>`` (its value in
    hexadecimal), so no value is lost and none is in an invalid encoding.

    The columns are those of the file, named as served (an empty or a repeated name
    too). ``cols`` picks some of them, matched without regard to case or underscores
    (``"case_id"`` finds ``"CaseID"``), so that a publisher's respelling of a name does
    not break a call; an exact name is preferred.

    The values are those the file holds. Every column is read as text; an empty field
    and the text ``NA`` are missing values. A column becomes numbers only when every
    value in it is a plain decimal number that a number holds exactly as written:
    digits with at most a leading minus, a decimal point and an exponent, no leading
    zero, at most 15 significant digits, and not so large or so small that a number
    cannot hold it (``"1e400"``, ``"1e-400"`` and ``"1e-320"`` stay text). So
    identifiers such as ``"007"`` (not the same as ``"7"``), long identifiers, dates
    and codes such as ``"F"`` stay text, and no column becomes logical. A column of
    whole numbers within R's integer range is integer, any other numeric column double.

    Errors: a key the manifest does not list; a table listed without a SHA-256; a file
    that does not match it; a line with more or fewer fields than the header, a quote
    inside a field that is not in quotes, a quoted field never closed, text after a
    closing quote or a NUL byte (each naming the line); a table whose number of rows is
    not the one the manifest lists; a column the table does not have, or a name that
    matches more than one; a service that cannot be reached, answers with an error or
    does not answer in time (60 seconds for the manifest, 600 for a table, or
    ``getOption("timeout")`` if longer).

    **Other languages**

    The function is in the command line (``crimlab odtab ...``) and in the Python, Go,
    Rust, Java and JavaScript bindings, by the same name and arguments. There the
    request it makes and the reading of each answer are the package's C++ code
    (cli/jweb.inc; R keeps its own reading and base R's download functions, and
    reference cases check that both give the same result from the same answers). The
    bytes are moved by each language's standard library (Python ``urllib``, Go
    ``net/http``, Java ``java.net.http``, JavaScript ``fetch()``); the command line and
    the Rust crate fetch over https through noqtis when built with it, else through the
    system's libcurl, loaded when needed, else refuse with "built without HTTPS
    support: install noqtis and rebuild, or pass a saved response" (``crimlab -V`` names
    the transport). Each also runs from saved answers (``crimlab -r FILE``, the argument
    ``resp``) and from a fetch function of the caller's. Each sends the User-Agent
    ``crimlab/<version> (+https://crimlab.dev)`` and no other header of its own,
    verifies certificates and host names, follows redirects only to the same host and
    never from https to http, and keeps nothing but what R keeps. noqtis speaks TLS 1.3
    only: until it speaks TLS 1.2 its transport cannot reach the hosts that offer
    nothing newer (Statistics Canada's www150.statcan.gc.ca and the Socrata portals of
    New York City, Chicago and Los Angeles, as of November 2026); libcurl and the
    standard libraries can. R's fetching of a large file in chunks that a later call
    continues is R's alone: elsewhere a file comes in one request, tried again as R
    tries it.

    **Large files and poor connections**

    Downloads made by ``odtab()``, ``srcget()``, ``ovrget()`` and the other functions
    that fetch data are retried and resumed as follows. A request that times out, loses
    its connection or meets a busy server (429 or 5xx) is tried again, after a pause
    that doubles each time, with some randomness, up to a minute (longer if the server
    asks for it with Retry-After); a request the server refuses outright (400, 401,
    403, 404, 410) is not. A file of more than one chunk (8 MiB) from a server that
    serves byte ranges is fetched in chunks, four at a time, into part files beside the
    destination (named ``.crimlab-*``); each is checked for its length, and the file
    appears only when all are there and joined. When a download stops (an error, a lost
    connection, ``Ctrl-C``), calling the function again continues it: the chunks
    already complete are kept, also in a later session, unless the server now serves
    another version of the file (another ETag or size), which is then fetched from the
    start. Four options change this: ``crimlab.dl.chunk`` (bytes in a chunk; ``Inf`` or
    ``0`` for no chunks), ``crimlab.dl.pool`` (chunks at once, 1 to 8; 1 for one after
    the other), ``crimlab.dl.retries`` (tries after the first, default 5) and
    ``crimlab.dl.wait`` (the longest pause in seconds, default 60), as in
    ``options(crimlab.dl.chunk = Inf)``.

    **Requests and licence**

    ``odls()`` makes one GET of ``<base>/manifest.json``; ``odtab()`` that one and,
    unless a matching copy is kept, a GET of ``<base>/<db>/<table>.csv.gz`` (``db`` and
    ``table`` from the table's entry in the manifest), written to a part file in the
    cache folder and kept only when its SHA-256 matches. When the service cannot be
    reached the call stops with an error and returns nothing; a kept copy is not used
    without the manifest. The tables are their publishers', mirrored under the licence
    each publisher states (the manifest's ``meta`` of a table names it, as
    ``indtabs()`` shows); read it before redistributing a table. The package itself
    holds no table.

    **References**

    National Institute of Standards and Technology (2015). *Secure Hash Standard
    (SHS)*. Federal Information Processing Standards Publication 180-4, section 6.2
    (SHA-256). `https://doi.org/10.6028/NIST.FIPS.180-4
    <https://doi.org/10.6028/NIST.FIPS.180-4>`__

    Shafranovich, Y. (2005). *Common Format and MIME Type for Comma-Separated Values
    (CSV) Files*. Request for Comments 4180. RFC Editor.
    `https://doi.org/10.17487/RFC4180 <https://doi.org/10.17487/RFC4180>`__

    Yergeau, F. (2003). *UTF-8, a transformation format of ISO 10646*. Request for
    Comments 3629. RFC Editor. `https://doi.org/10.17487/RFC3629
    <https://doi.org/10.17487/RFC3629>`__

    .. rdoc end

    """
    return run("odls", {"base": base}, fetch, resp)


def odtab(key: Any, cols: Any = None, refresh: Any = None, base: Any = None, fetch: Optional[Fetch] = None,
          resp: Optional[list] = None) -> Any:
    """One table of the data service, checked against its SHA-256 and kept

    .. rdoc begin

    Parameters
    ----------
    key
        A table's key, as ``odls()`` lists it.
    cols
        The names of the columns to keep, or ``NULL`` (all).
    refresh
        ``TRUE`` downloads the table again even when the cache holds a copy that
        matches.
    base
        The address of the service, or of a mirror of it (a folder holding
        ``manifest.json`` and ``<db>/<table>.csv.gz``, which may be a ``file://``
        address). The default is ``getOption("crimlab.data")``, or the project's
        service when that is not set.

    Returns
    -------
    ``odls()`` a data frame with a row per table: ``key`` (character), ``rows``
    (numeric, as the manifest lists it), ``bytes`` (numeric, of the gzip file; ``NA``
    where the manifest does not say), ``sha256`` (character, 64 lower-case hexadecimal
    digits; ``NA`` for a table that cannot be checked) and ``columns``, a list of
    character vectors of the column names. ``odtab()`` the table as a data frame, its
    columns character, integer or double as described above, in the file's order (or in
    the order of ``cols``). The table carries the record of what was read as the
    attribute ``"prov"``: the address, size and SHA-256 of the file, the reader and its
    version, the columns and the rows (``custseal()`` uses it). Without the internet,
    or when the publisher does not answer, a message saying why and an invisible
    ``NULL`` (no error).

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    A downloaded file is used only when its SHA-256 is the one the manifest lists. When
    it is not, the manifest is read once more (the table may have been replaced between
    the two requests) and, if the file still does not match, it is deleted and
    ``odtab()`` stops. A table the manifest lists without a SHA-256 cannot be checked
    and is not loaded.

    Tables are kept in ``tools::R_user_dir("crimlab",`` ``"cache")``. A kept file is
    used again only while its SHA-256 is the one the manifest lists now; otherwise, or
    with ``refresh = TRUE``, the table is downloaded again. On POSIX, the cache folder is
    held open while a table is read or written, so replacing its name does not redirect
    that work. The bytes kept are the bytes whose SHA-256 was checked. Windows uses the
    previous path-based handling, without that protection against path swaps.

    The file is read as CSV (RFC 4180): fields separated by commas, a field in double
    quotes may hold commas, line breaks and doubled quotes, lines end in LF or CRLF, a
    byte order mark is skipped. A blank line is a row of a table of one column (its
    value missing), and is skipped in a wider table, as ``read.csv()`` skips it. Bytes
    that are not valid UTF-8 are kept as text, each written ``<xx>`` (its value in
    hexadecimal), so no value is lost and none is in an invalid encoding.

    The columns are those of the file, named as served (an empty or a repeated name
    too). ``cols`` picks some of them, matched without regard to case or underscores
    (``"case_id"`` finds ``"CaseID"``), so that a publisher's respelling of a name does
    not break a call; an exact name is preferred.

    The values are those the file holds. Every column is read as text; an empty field
    and the text ``NA`` are missing values. A column becomes numbers only when every
    value in it is a plain decimal number that a number holds exactly as written:
    digits with at most a leading minus, a decimal point and an exponent, no leading
    zero, at most 15 significant digits, and not so large or so small that a number
    cannot hold it (``"1e400"``, ``"1e-400"`` and ``"1e-320"`` stay text). So
    identifiers such as ``"007"`` (not the same as ``"7"``), long identifiers, dates
    and codes such as ``"F"`` stay text, and no column becomes logical. A column of
    whole numbers within R's integer range is integer, any other numeric column double.

    Errors: a key the manifest does not list; a table listed without a SHA-256; a file
    that does not match it; a line with more or fewer fields than the header, a quote
    inside a field that is not in quotes, a quoted field never closed, text after a
    closing quote or a NUL byte (each naming the line); a table whose number of rows is
    not the one the manifest lists; a column the table does not have, or a name that
    matches more than one; a service that cannot be reached, answers with an error or
    does not answer in time (60 seconds for the manifest, 600 for a table, or
    ``getOption("timeout")`` if longer).

    **Other languages**

    The function is in the command line (``crimlab odtab ...``) and in the Python, Go,
    Rust, Java and JavaScript bindings, by the same name and arguments. There the
    request it makes and the reading of each answer are the package's C++ code
    (cli/jweb.inc; R keeps its own reading and base R's download functions, and
    reference cases check that both give the same result from the same answers). The
    bytes are moved by each language's standard library (Python ``urllib``, Go
    ``net/http``, Java ``java.net.http``, JavaScript ``fetch()``); the command line and
    the Rust crate fetch over https through noqtis when built with it, else through the
    system's libcurl, loaded when needed, else refuse with "built without HTTPS
    support: install noqtis and rebuild, or pass a saved response" (``crimlab -V`` names
    the transport). Each also runs from saved answers (``crimlab -r FILE``, the argument
    ``resp``) and from a fetch function of the caller's. Each sends the User-Agent
    ``crimlab/<version> (+https://crimlab.dev)`` and no other header of its own,
    verifies certificates and host names, follows redirects only to the same host and
    never from https to http, and keeps nothing but what R keeps. noqtis speaks TLS 1.3
    only: until it speaks TLS 1.2 its transport cannot reach the hosts that offer
    nothing newer (Statistics Canada's www150.statcan.gc.ca and the Socrata portals of
    New York City, Chicago and Los Angeles, as of November 2026); libcurl and the
    standard libraries can. R's fetching of a large file in chunks that a later call
    continues is R's alone: elsewhere a file comes in one request, tried again as R
    tries it.

    **Large files and poor connections**

    Downloads made by ``odtab()``, ``srcget()``, ``ovrget()`` and the other functions
    that fetch data are retried and resumed as follows. A request that times out, loses
    its connection or meets a busy server (429 or 5xx) is tried again, after a pause
    that doubles each time, with some randomness, up to a minute (longer if the server
    asks for it with Retry-After); a request the server refuses outright (400, 401,
    403, 404, 410) is not. A file of more than one chunk (8 MiB) from a server that
    serves byte ranges is fetched in chunks, four at a time, into part files beside the
    destination (named ``.crimlab-*``); each is checked for its length, and the file
    appears only when all are there and joined. When a download stops (an error, a lost
    connection, ``Ctrl-C``), calling the function again continues it: the chunks
    already complete are kept, also in a later session, unless the server now serves
    another version of the file (another ETag or size), which is then fetched from the
    start. Four options change this: ``crimlab.dl.chunk`` (bytes in a chunk; ``Inf`` or
    ``0`` for no chunks), ``crimlab.dl.pool`` (chunks at once, 1 to 8; 1 for one after
    the other), ``crimlab.dl.retries`` (tries after the first, default 5) and
    ``crimlab.dl.wait`` (the longest pause in seconds, default 60), as in
    ``options(crimlab.dl.chunk = Inf)``.

    **Requests and licence**

    ``odls()`` makes one GET of ``<base>/manifest.json``; ``odtab()`` that one and,
    unless a matching copy is kept, a GET of ``<base>/<db>/<table>.csv.gz`` (``db`` and
    ``table`` from the table's entry in the manifest), written to a part file in the
    cache folder and kept only when its SHA-256 matches. When the service cannot be
    reached the call stops with an error and returns nothing; a kept copy is not used
    without the manifest. The tables are their publishers', mirrored under the licence
    each publisher states (the manifest's ``meta`` of a table names it, as
    ``indtabs()`` shows); read it before redistributing a table. The package itself
    holds no table.

    **References**

    National Institute of Standards and Technology (2015). *Secure Hash Standard
    (SHS)*. Federal Information Processing Standards Publication 180-4, section 6.2
    (SHA-256). `https://doi.org/10.6028/NIST.FIPS.180-4
    <https://doi.org/10.6028/NIST.FIPS.180-4>`__

    Shafranovich, Y. (2005). *Common Format and MIME Type for Comma-Separated Values
    (CSV) Files*. Request for Comments 4180. RFC Editor.
    `https://doi.org/10.17487/RFC4180 <https://doi.org/10.17487/RFC4180>`__

    Yergeau, F. (2003). *UTF-8, a transformation format of ISO 10646*. Request for
    Comments 3629. RFC Editor. `https://doi.org/10.17487/RFC3629
    <https://doi.org/10.17487/RFC3629>`__

    .. rdoc end

    in R's cache folder: R's ``odtab()``."""
    return run("odtab", {"key": key, "cols": cols, "refresh": refresh, "base": base}, fetch, resp)


def indtabs(pat: Any = None, base: Any = None, fetch: Optional[Fetch] = None,
            resp: Optional[list] = None) -> Any:
    """The service's tables of Indigenous statistics: R's ``indtabs()``.


    .. rdoc begin

    Parameters
    ----------
    pat
        A regular expression matched against the descriptions without regard to case,
        or ``NULL`` (the default: all tables).
    base
        The address of the service, or of a mirror of it (a folder holding
        ``manifest.json`` and ``<db>/<table>.csv.gz``, which may be a ``file://``
        address). The default is ``getOption("crimlab.data")``, or the project's
        service when that is not set.

    Returns
    -------
    A data frame with a row per table: ``key`` (character, the ``odtab()`` key),
    ``rows`` (numeric, the table's row count as the manifest states it),
    ``description``, ``licence`` and ``source`` (character, from the manifest; ``""``
    where it states none). Without the internet, or when the publisher does not answer,
    a message saying why and an invisible ``NULL`` (no error).

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    Only openly licensed tables of aggregates are mirrored. The data of the First
    Nations Information Governance Centre (the First Nations Regional Health Survey and
    its companions) are governed by the OCAP principles of ownership, control, access
    and possession, and are not; they are asked for from the Centre.

    Errors: ``pat`` not one non-empty string or not a valid regular expression; those
    of ``odls()``.

    The list is read from the service's manifest, one GET of ``<base>/manifest.json``
    (waiting at most 60 seconds), and filtered to the keys starting
    ``statcan_indigenous/`` or ``census2021_ipp/``; when the service cannot be reached
    the call stops with an error and returns nothing. No table is downloaded.

    **Other languages**

    The function is in the command line (``crimlab indtabs ...``) and in the Python, Go,
    Rust, Java and JavaScript bindings, by the same name and arguments. There the
    request it makes and the reading of each answer are the package's C++ code
    (cli/jweb.inc; R keeps its own reading and base R's download functions, and
    reference cases check that both give the same result from the same answers). The
    bytes are moved by each language's standard library (Python ``urllib``, Go
    ``net/http``, Java ``java.net.http``, JavaScript ``fetch()``); the command line and
    the Rust crate fetch over https through noqtis when built with it, else through the
    system's libcurl, loaded when needed, else refuse with "built without HTTPS
    support: install noqtis and rebuild, or pass a saved response" (``crimlab -V`` names
    the transport). Each also runs from saved answers (``crimlab -r FILE``, the argument
    ``resp``) and from a fetch function of the caller's. Each sends the User-Agent
    ``crimlab/<version> (+https://crimlab.dev)`` and no other header of its own,
    verifies certificates and host names, follows redirects only to the same host and
    never from https to http, and keeps nothing but what R keeps. noqtis speaks TLS 1.3
    only: until it speaks TLS 1.2 its transport cannot reach the hosts that offer
    nothing newer (Statistics Canada's www150.statcan.gc.ca and the Socrata portals of
    New York City, Chicago and Los Angeles, as of November 2026); libcurl and the
    standard libraries can. R's fetching of a large file in chunks that a later call
    continues is R's alone: elsewhere a file comes in one request, tried again as R
    tries it.

    **References**

    Statistics Canada (2023). *Indigenous Population Profile, 2021 Census of
    Population*. Catalogue no. 98-510-X. Ottawa.

    Statistics Canada. *Statistics Canada Open Licence*.
    `https://www.statcan.gc.ca/en/reference/licence
    <https://www.statcan.gc.ca/en/reference/licence>`__

    .. rdoc end

    """
    return run("indtabs", {"pat": pat, "base": base}, fetch, resp)


def indiex(name: Any = None, load: Any = None, base: Any = None, fetch: Optional[Fetch] = None,
           resp: Optional[list] = None) -> Any:
    """The tables on one subject, or the first of them: R's ``indiex()``.


    .. rdoc begin

    Parameters
    ----------
    name
        The subject: ``"health"``, ``"mentalhealth"``, ``"wellbeing"``, ``"suicide"``,
        ``"censuspop"``, ``"censushh"``, ``"lifeexp"`` or ``"infantmort"`` (default
        ``"health"``). The rule: the rows of ``indtabs()`` whose description matches,
        without regard to case, the regular expression of the subject: ``health``
        ``"health indicator|chronic condition|health characteristic"``, ``mentalhealth``
        ``"mental health"``, ``wellbeing`` ``"well-?being|life satisfaction"``,
        ``suicide`` ``"suicid"``, ``censuspop`` ``"population|identity"``, ``censushh``
        ``"household|dwelling"``, ``lifeexp`` ``"life expectancy"``, ``infantmort``
        ``"infant mortal"``; for ``censuspop`` and ``censushh`` only the keys starting
        ``census2021_ipp/`` are kept. "First" is the first in the manifest's order.
    load
        ``FALSE`` (default) lists; ``TRUE`` loads the first table found, with
        ``odtab()``.
    base
        The address of the service, or of a mirror of it (a folder holding
        ``manifest.json`` and ``<db>/<table>.csv.gz``, which may be a ``file://``
        address). The default is ``getOption("crimlab.data")``, or the project's
        service when that is not set.

    Returns
    -------
    The rows of ``indtabs()`` for the subject (same columns); with ``load = TRUE``, the
    first of those tables as ``odtab()`` returns it. Without the internet, or when the
    publisher does not answer, a message saying why and an invisible ``NULL`` (no
    error).

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    The package holds no data: the tables are Statistics Canada's, mirrored by the
    service under the Statistics Canada Open Licence and loaded and checked by
    ``odtab()``. A subject is matched by words in a table's description, so a table the
    service adds later is found without a new release; a subject with no table there
    gives a data frame of no rows.

    Errors: ``name`` not one of the subjects; ``load`` not ``TRUE`` or ``FALSE``; with
    ``load``, a subject with no table; those of ``indtabs()`` and ``odtab()``.

    **Other languages**

    The function is in the command line (``crimlab indiex ...``) and in the Python, Go,
    Rust, Java and JavaScript bindings, by the same name and arguments. There the
    request it makes and the reading of each answer are the package's C++ code
    (cli/jweb.inc; R keeps its own reading and base R's download functions, and
    reference cases check that both give the same result from the same answers). The
    bytes are moved by each language's standard library (Python ``urllib``, Go
    ``net/http``, Java ``java.net.http``, JavaScript ``fetch()``); the command line and
    the Rust crate fetch over https through noqtis when built with it, else through the
    system's libcurl, loaded when needed, else refuse with "built without HTTPS
    support: install noqtis and rebuild, or pass a saved response" (``crimlab -V`` names
    the transport). Each also runs from saved answers (``crimlab -r FILE``, the argument
    ``resp``) and from a fetch function of the caller's. Each sends the User-Agent
    ``crimlab/<version> (+https://crimlab.dev)`` and no other header of its own,
    verifies certificates and host names, follows redirects only to the same host and
    never from https to http, and keeps nothing but what R keeps. noqtis speaks TLS 1.3
    only: until it speaks TLS 1.2 its transport cannot reach the hosts that offer
    nothing newer (Statistics Canada's www150.statcan.gc.ca and the Socrata portals of
    New York City, Chicago and Los Angeles, as of November 2026); libcurl and the
    standard libraries can. R's fetching of a large file in chunks that a later call
    continues is R's alone: elsewhere a file comes in one request, tried again as R
    tries it.

    **References**

    Statistics Canada (2023). *Indigenous Population Profile, 2021 Census of
    Population*. Catalogue no. 98-510-X. Ottawa.

    Statistics Canada. *Statistics Canada Open Licence*.
    `https://www.statcan.gc.ca/en/reference/licence
    <https://www.statcan.gc.ca/en/reference/licence>`__

    .. rdoc end

    """
    return run("indiex", {"name": name, "load": load, "base": base}, fetch, resp)


def fbiget(what: Any = None, place: Any = None, offense: Any = None, from_: Any = None, to: Any = None,
           type: Any = None, key: Any = None, wait: Any = None, fetch: Optional[Fetch] = None,  # noqa: A002
           resp: Optional[list] = None) -> Any:
    """A table of the FBI's Crime Data Explorer interface: R's ``fbiget()``.
    The key is ``key`` or the environment variable FBI_API_KEY; it is sent

    .. rdoc begin

    Parameters
    ----------
    what
        The group of the interface: ``"summarized"`` (the default), ``"arrest"``,
        ``"hate"``, ``"nibrs"``, ``"shr"``, ``"property"``, ``"pe"`` or ``"agency"``.
    place
        ``NULL`` (the nation), a state's postal abbreviation (``"VT"``) or an agency's
        ORI (``"VT0090200"``, as ``"agency"`` lists).
    offense
        The offense (or bias) code, as above. ``NULL`` (the default) means ``"all"``
        for ``"arrest"`` and ``"hate"`` and is refused for the other groups that need a
        code.
    from_
        The first and last years (``to`` is ``from`` by default); not used for
        ``"agency"``.
    to
        The first and last years (``to`` is ``from`` by default); not used for
        ``"agency"``.
    type
        ``"counts"`` (the default) or ``"totals"``, for the groups that take it.
    key
        The api.data.gov key; ``NULL`` reads ``FBI_API_KEY``.
    wait
        The seconds to wait for the answer. Default ``60``.

    Returns
    -------
    A data frame: for ``"agency"`` a row per agency with the fields the interface gives
    (``ori``, ``agency_name``, ``agency_type_name``, ``counties``, ``is_nibrs``,
    ``nibrs_start_date``, ``latitude``, ``longitude``, ...); otherwise ``table``,
    ``series``, ``period``, ``year``, ``month`` (``NA`` for a year) and ``value``. The
    attribute ``source`` holds ``url`` (without the key) and ``fetched`` (the time,
    UTC). When the download fails (no internet, the key refused, no answer in time), a
    message saying why and an invisible ``NULL`` (no error).

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    The interface needs a key: a free one from api.data.gov
    (`https://api.data.gov/signup/ <https://api.data.gov/signup/>`__), given as ``key``
    or, better, in the environment variable ``FBI_API_KEY`` (in ``~/.Renviron``). The
    key is sent as the ``X-Api-Key`` header, never in the address; it is not printed,
    not kept, and not in any message or in the ``source`` attribute. It goes only to
    ``api.usa.gov``: R's download follows any redirect with the header, so each address
    is first asked without the key, and one that redirects is refused with the key
    never sent.

    The offense codes are those of the interface's documentation (its OpenAPI
    description on the Explorer's "API" page): for ``"summarized"`` ``"V"`` (violent
    crime), ``"P"`` (property crime), ``"HOM"``, ``"RPE"``, ``"ROB"``, ``"ASS"``,
    ``"BUR"``, ``"LAR"``, ``"MVT"``, ``"ARS"``; for ``"arrest"`` ``"all"`` or an arrest
    offense code (``"11"`` murder and nonnegligent homicide, ...); for ``"hate"``
    ``"all"`` or a bias code (``"12"`` anti-Black or African American, ...); for
    ``"nibrs"`` a NIBRS offense code (``"13A"`` aggravated assault, ``"23H"`` all other
    larceny, ...); for ``"property"`` an expanded property offense code. ``"arrest"``
    and ``"hate"`` take ``"all"`` when ``offense`` is ``NULL``. A code the interface
    does not know is refused by it (400).

    The answer is a set of series, each a value by month (``"01-2022"``) or by year:
    its rows are flattened to ``table`` (where the series sits in the answer, as
    ``"offenses/rates"`` or ``"actuals"``), ``series`` (its name, as
    ``"Vermont Offenses"``), ``period``, ``year``, ``month`` and ``value``. Rates are
    per 100,000 people, as the answer's own headers say, and the answer carries the
    population covered by the reporting agencies
    (``"tooltips/Percent of Population Coverage"``, ``"populations/..."``): a count of a
    state where agencies do not all report is a count of those that do (Maltz and
    Targonski 2002).

    Errors: ``what`` or ``type`` not one of the choices; ``place`` not a state
    abbreviation or an ORI, or not a state for ``"agency"``; ``offense`` missing where
    it is needed, given where it is not used, or not a code; ``from`` or ``to`` not a
    year of four digits, or ``from`` after ``to``; no key, or a key that is not
    letters, digits, - and \\\\_; the interface that refuses the key (403) or the request
    (400), cannot be reached or answers with something that is not JSON.

    Offense is the FBI's spelling, in its codes, its names and the tables of its files,
    and so in the argument ``offense``; the package writes offence elsewhere.

    **Other languages**

    The function is in the command line (``crimlab fbiget ...``) and in the Python, Go,
    Rust, Java and JavaScript bindings, by the same name and arguments. There the
    request it makes and the reading of each answer are the package's C++ code
    (cli/jweb.inc; R keeps its own reading and base R's download functions, and
    reference cases check that both give the same result from the same answers). The
    bytes are moved by each language's standard library (Python ``urllib``, Go
    ``net/http``, Java ``java.net.http``, JavaScript ``fetch()``); the command line and
    the Rust crate fetch over https through noqtis when built with it, else through the
    system's libcurl, loaded when needed, else refuse with "built without HTTPS
    support: install noqtis and rebuild, or pass a saved response" (``crimlab -V`` names
    the transport). Each also runs from saved answers (``crimlab -r FILE``, the argument
    ``resp``) and from a fetch function of the caller's. Each sends the User-Agent
    ``crimlab/<version> (+https://crimlab.dev)`` and no other header of its own (and
    ``X-Api-Key``, the key, sent to api.usa.gov only), verifies certificates and host
    names, follows redirects only to the same host and never from https to http, and
    keeps nothing but what R keeps. noqtis speaks TLS 1.3 only: until it speaks TLS 1.2
    its transport cannot reach the hosts that offer nothing newer (Statistics Canada's
    www150.statcan.gc.ca and the Socrata portals of New York City, Chicago and Los
    Angeles, as of November 2026); libcurl and the standard libraries can. R's fetching
    of a large file in chunks that a later call continues is R's alone: elsewhere a
    file comes in one request, tried again as R tries it.

    **References**

    Federal Bureau of Investigation. *Crime Data Explorer*, and its API documentation
    (the "API" page of the Explorer). `https://cde.ucr.cjis.gov/
    <https://cde.ucr.cjis.gov/>`__

    api.data.gov. *Developer Manual*. `https://api.data.gov/docs/developer-manual/
    <https://api.data.gov/docs/developer-manual/>`__

    Maltz, M. D. and Targonski, J. (2002). A note on the use of county-level UCR data.
    *Journal of Quantitative Criminology*, 18(3), 297-318.
    `https://doi.org/10.1023/A:1016060020848
    <https://doi.org/10.1023/A:1016060020848>`__

    Kaplan, J. (2025). *Decoding FBI Crime Data: Uniform Crime Reporting (UCR) Program
    Data: An Opinionated Guide to FBI Data*. `https://ucrbook.com/
    <https://ucrbook.com/>`__

    .. rdoc end

    to api.usa.gov only and never kept or shown."""
    return run("fbiget", {"what": what, "place": place, "offense": offense, "from": from_, "to": to,
                          "type": type, "key": key, "wait": wait}, fetch, resp)


def fbiblk(set: Any = None, state: Any = None, year: Any = None, dir: Any = None,  # noqa: A002
           over: Any = None, wait: Any = None, fetch: Optional[Fetch] = None, resp: Optional[list] = None) -> Any:
    """The FBI's bulk files, listed or downloaded to ``dir``: R's ``fbiblk()``.


    .. rdoc begin

    Parameters
    ----------
    set
        ``"nibrs"`` (the default), ``"srs"``, ``"hate"``, ``"leoka"`` or ``"alt"``.
    state
        ``NULL`` (all), or the states of the NIBRS files: postal abbreviations such as
        ``"VT"``.
    year
        ``NULL`` (all), or the years.
    dir
        ``NULL`` (list only), or the folder to download the files listed into.
    wait
        The seconds to wait for the file, one positive number (default 600;
        ``getOption("timeout")`` when that is longer).

    Returns
    -------
    A data frame with a row per file: ``set``, ``file`` (the collection: ``"incident"``
    for NIBRS, the master file's id, the LEOKA collection), ``state`` (``NA`` but for
    NIBRS), ``year``, ``key`` (the file's name on the FBI's storage), ``url`` and
    ``bytes`` (``NA`` until downloaded); with ``dir``, also ``path`` and ``sha256``.
    For ``"alt"``: ``title``, ``publisher``, ``doi`` and ``url``. Without the internet,
    or when the publisher does not answer, a message saying why and an invisible
    ``NULL`` (no error).

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    The list is read at every call from the indexes the Crime Data Explorer's page
    reads (``assets/JSON/downloads/`` and ``assets/JSON/participation.json`` of the web
    application), so a year the FBI adds is listed without a new release. A NIBRS file
    is listed for each year from a state's first year of NIBRS data (not before 1985,
    as the page lists them) to the page's publication year, less the years the page
    says have no data. The files themselves are on the FBI's storage behind addresses
    signed for 15 minutes: ``url`` is the address of the Explorer's service that signs
    one, and a download asks it first. A listed file the service does not hold is
    refused.

    The files are the FBI's, published as public information; the copies at ICPSR and
    openICPSR are under their own terms. Data of agencies that report part of the year,
    or not at all, are a known trap of these files (Maltz and Targonski 2002): read the
    documentation of each.

    Errors: ``set`` not one of the five; ``state`` not two-letter state abbreviations,
    or given for a set other than ``"nibrs"``; ``year`` not whole numbers; ``dir`` not
    a folder that exists; the Explorer that cannot be reached or answers with something
    else; those of ``srcget()``.

    **Other languages**

    The function is in the command line (``crimlab fbiblk ...``) and in the Python, Go,
    Rust, Java and JavaScript bindings, by the same name and arguments. There the
    request it makes and the reading of each answer are the package's C++ code
    (cli/jweb.inc; R keeps its own reading and base R's download functions, and
    reference cases check that both give the same result from the same answers). The
    bytes are moved by each language's standard library (Python ``urllib``, Go
    ``net/http``, Java ``java.net.http``, JavaScript ``fetch()``); the command line and
    the Rust crate fetch over https through noqtis when built with it, else through the
    system's libcurl, loaded when needed, else refuse with "built without HTTPS
    support: install noqtis and rebuild, or pass a saved response" (``crimlab -V`` names
    the transport). Each also runs from saved answers (``crimlab -r FILE``, the argument
    ``resp``) and from a fetch function of the caller's. Each sends the User-Agent
    ``crimlab/<version> (+https://crimlab.dev)`` and no other header of its own,
    verifies certificates and host names, follows redirects only to the same host and
    never from https to http, and keeps nothing but what R keeps. noqtis speaks TLS 1.3
    only: until it speaks TLS 1.2 its transport cannot reach the hosts that offer
    nothing newer (Statistics Canada's www150.statcan.gc.ca and the Socrata portals of
    New York City, Chicago and Los Angeles, as of November 2026); libcurl and the
    standard libraries can. R's fetching of a large file in chunks that a later call
    continues is R's alone: elsewhere a file comes in one request, tried again as R
    tries it.

    **References**

    Federal Bureau of Investigation. *Crime Data Explorer: Documents & Downloads*.
    `https://cde.ucr.cjis.gov/ <https://cde.ucr.cjis.gov/>`__

    Kaplan, J. (2025). *Decoding FBI Crime Data: Uniform Crime Reporting (UCR) Program
    Data: An Opinionated Guide to FBI Data*. `https://ucrbook.com/
    <https://ucrbook.com/>`__

    Maltz, M. D. and Targonski, J. (2002). A note on the use of county-level UCR data.
    *Journal of Quantitative Criminology*, 18(3), 297-318.
    `https://doi.org/10.1023/A:1016060020848
    <https://doi.org/10.1023/A:1016060020848>`__

    .. rdoc end

    """
    return run("fbiblk", {"set": set, "state": state, "year": year, "dir": dir, "over": over, "wait": wait},
               fetch, resp)

