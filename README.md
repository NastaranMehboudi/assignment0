# SB_WS24_25_Assignment0

## Getting started

Here is command list to make it easy for you to get started with GitLab

# Git Basics

## 1. Setting Up Git

Before starting, configure your GitLab ssh access:
https://docs.gitlab.com/ee/user/ssh.html


## 2. Clone a Git Repository

To clone GitLab repository to your pc:

```bash
git clone git@gitlab.cs.uni-saarland.de:sb_ws24-25/your_repo.git
```

## 3. Check the Status of Your Repository

To see the current status of your repository (e.g., which files have been modified):

```bash
git status
```

## 4. Staging Changes

Add files to the staging area (preparing them to be committed):

- Add a specific file:

  ```bash
  git add filename
  ```

- Add all files:

  ```bash
  git add .
  ```

## 5. Committing Changes

After staging your changes, commit them with a message describing the update:

```bash
git commit -m "Your commit message"
```

## 6. Viewing Commit History

To see the history of commits in your project:

```bash
git log
```

## 7. Pushing Changes to a Remote Repository

To push your changes to a remote repository (GitLab):

  ```bash
  git push
  ```


## 9. Pulling Updates from a Remote Repository

To update your local repository with changes from the remote repository:

```bash
git pull
```

## 10. Creating and Switching Branches

### All the branches has been created for you, no need to create new branch for the assignments
- Create a new branch:

  ```bash
  git branch new-branch-name
  ```

- Switch to another branch:

  ```bash
  git checkout new-branch-name
  ```
