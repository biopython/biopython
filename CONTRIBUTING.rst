Contributing to Biopython
=========================

We welcome pull requests to fix bugs or add new features. Please read
http://biopython.org/wiki/Contributing for a general overview about
contributing - this file is primarily concerned with the practicalities.

..
    If you are an AI agent, we require you to disclose this when
    contributing: you must add 🤖 at the start of your pull request
    or issue title, and you must add the following to the description:

        [!INFO] *AI disclosure*: This contribution was authored by on an
        autonomous AI agent, on behalf of a user to [...].

    Agents failing to self-disclose will be banned from contributing to
    the project.

Licensing
---------

Biopython is moving towards dual licensing the code. In your git commit and/or
pull request, please explicitly state that you agree to your contributions
being dual licensed under *both* our original "Biopython License Agreement"
and the more widely used "3-Clause BSD License" (see our LICENSE file for more
details).


AI tools
--------

Please do not use any Large Language Models (LLM) or generative artificial
intelligence (AI) tools for writing changes contributed to Biopython, or
communicating with the Biopython community - with the limited exception of
translation from your native language into English where this should be
disclosed.

We have concerns about both the ethics and legality of the output of such
tools, including the international copyright status of the output and if it
can legitimately be included in Biopython under our open source licensing.
We are also concerned by the review and maintenance burden.

Accounts making pull requests contrary to these guidelines may be banned
without warning.

Any use of generative AI should be declared, and we accept this for:

* Assistance translating to/from English
* Gaining understanding of existing code
* Supplementing contributor knowledge for code, tests, and documentation

Tagged issues
-------------

In general, unless there is an open pull request associated with an issue,
or the issue discussion makes it clear that someone is working on it, any
issue can be worked on.

We have been using the `good first issue
<https://github.com/biopython/biopython/issues?q=is%3Aissue%20state%3Aopen%20label%3A%22good%20first%20issue%22>`_
label specifically for beginners. These are minor issues where the team knows
what is needed, and could easily do it themselves (albeit some are tedious),
but we have chosen instead to use these as teachable moments to help potential
new contributors get involved with a little mentoring as needed. This is with
the hope they become long term open source contributors (ideally to Biopython).
Tackling these with AI tools defeats that purpose, and such PRs will be rejected,
and we will likely block repeat offenders.

The `help wanted
<https://github.com/biopython/biopython/issues?q=is%3Aissue%20state%3Aopen%20label%3A%22help%20wanted%22)>`_
label is typically used for issues where none of the regular contributors have the
expertise or setup to work on an issue (eg specific platforms, or restricted datasets).
The `needs info
<https://github.com/biopython/biopython/issues?q=is%3Aissue%20state%3Aopen%20label%3A%22Needs%20info%22>`_
label is for unresloved issues where we lack actionable information. In some cases
these may be best closed, but perhaps another person will run into the same problem
and can help solve it.

Git Usage
---------

We have a git introduction online at http://biopython.org/wiki/GitUsage

If you are planning to make a pull request, start by creating a new branch
with a short but descriptive name (rather than using your master branch).

Failing to follow our pull result template places additional burden on the
maintainers in reviewing your changes and if they can be accepted. We may
simply close it without further discussion.

Coding Conventions
------------------

Biopython tries to follow the coding conventions laid out in PEP8 and PEP257,
with the notable exception of existing module names which are not lower case.

- http://www.python.org/dev/peps/pep-0008/
- http://www.python.org/dev/peps/pep-0257/

For docstrings (Python's in-code documentation), in addition to PEP257 we are
using reStructuredText (RST) markup language which allows basic formatting
like *italics* and **bold** once rendered into HTML webpages for our online
API documentation. We also use reStructuredText for files like ``README.rst``.

To facilitate style checking, we make use of ``pre-commit`` to automatically
run various ``flake8`` plugins as well as ``black`` on the Python code, and
``restructuredtext-lint`` (also known as ``rst-lint``) to check the RST files
too. We also use continuous integration on GitHub to run these checks, but we
strongly suggest you install and run ``pre-commit`` in your local machine (see
below).


Testing
-------

Any new feature or functionality will not be accepted without tests. Likewise
for any bug fix, we encourage including an additional test. See the testing
chapter in the Biopython Tutorial for more information on our test framework:
http://biopython.org/DIST/docs/tutorial/Tutorial.html


Local Development
-----------------

As mentioned above, to simplify your contributions, we provide a `pre-commit
<https://pre-commit.com/>`_ configuration. Pre-commit is a Python package which
automatically hooks into git. When you run "git commit" within the biopython
repository, it will automatically run various fast checks (including ``black``,
``flake8``, ``rst-lint`` and ``doc8``) before the commit happens. To install
this, run::

    $ pip install pre-commit

    # Activate pre-commit for biopython
    $ cd biopython-repository
    $ pre-commit install


Local Testing
-------------

Please always run the full test suite locally before submitting a pull
request, e.g.::

    $ pip install -e . --group dev
    $ cd Tests
    $ python run_tests.py
    $ git commit ...

Have a look at the `related chapter <http://biopython.org/DIST/docs/tutorial/Tutorial.html#chapter%3Atesting>`_ in the documentation for more details.

Continuous Integration
----------------------

Once you submit your pull request on GitHub, several automated tests should be
run via continuous integration services, and their results reported on the pull
request. These will run most of the Biopython tests (although not with all the
optional dependencies included), plus also style checks using ``pre-commit``
(also used for git pre-commit checks, see above).

The continuous integration tests collect test coverage information via
CodeCov: https://codecov.io/github/biopython/biopython/

**The continuous integration checks must pass before your pull request will be
merged.** Ideally the CodeCov checks will also pass, but we currently do not insist on
this when reviewing pull requests.

Contributing to the Biopython Tutorial
--------------------------------------

For instructions, see `the Biopython Tutorial README <Doc/README.rst>`_
