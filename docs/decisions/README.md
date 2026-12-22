# Decisions

Each choice that binds the project has a file in this folder: licence, sources, limits, working rules. The files `NNNN-short-subject.md` are in order of number. This page does not list them, so that two pull requests that each add one do not conflict.

```sh
ls docs/decisions                                        # all of them
grep -l "Status: proposed" docs/decisions/0*.md          # those that wait for a maintainer
```

To write one, copy [template.md](template.md) and take a number that is free on `main` and in the open pull requests. Only a maintainer accepts a decision. An accepted decision is not rewritten: write a new one that replaces it, and change the status of the old one.
